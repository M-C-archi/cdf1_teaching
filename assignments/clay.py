#! python3
# -*- coding: utf-8 -*-
"""
CLAY CARVING SIMULATOR  -  Grasshopper Python component
=========================================================
A spinning ball of clay is carved by hand tools and shot at by small metal
balls (one at a time: each makes a hole, vanishes, and the next is fired). The clay is modelled as an
undrained, rate-sensitive rigid-plastic (Tresca / Bingham) solid whose
strength comes from its water content. Volume is conserved: whatever a tool
pushes aside is displaced into ridges, bow waves and crater rims, and only
cutting tools (wire loops) take material away as chips.

Physics used
------------
* Strength from water content (liquidity index, Wood 1990):
      LI  = (w - PL) / (LL - PL)
      s_u = 2 kPa * 100^(1 - LI)    -> ~2 kPa at the liquid limit (slurry),
                                       ~200 kPa at the plastic limit (leather-hard)
* Rate effect: s_u grows ~10 % per decade of strain rate (gamma_dot ~ v / r_tool),
  so a fast stroke with the same hand force cuts shallower.
* Pressing tools (ball, loop, knife): depth from bearing capacity
      F = N_c * s_u * A_contact,   N_c = 5.7 (rigid sphere on Tresca solid)
  (only the front half of a moving tool carries load).
* Impact tools (hammer / mallet): depth from energy balance
      1/2 m v^2 = integral N_c * s_u * A(z) dz
* Incompressible clay: the volume under the tool is pushed into a plastic zone
  about one contact radius wide (Prandtl slip-line field), biased forward
  (bow wave) and to the sides (ridges). Wire loops remove most of it.
* Yield-slope relaxation: rims steeper than the clay can hold flow back
  (wet clay rounds over, stiff clay keeps crisp burrs; leather-hard clay tears).
* Metal-ball impacts (Poncelet penetration):
      m v dv/dz = -(N_c s_u + 1/2 C_d rho_clay v^2) A(z)
  bearing resistance + inertial (drag) resistance; oblique hits make
  elongated holes and throw the rim downrange.
* Rotation: the clay spins about an axis; tools stay fixed in the world, so a
  held tool trims a ring (like a lathe or potter's wheel).
* Self-weight check: critical standing height H_c = 3.85 s_u / (rho g)
  (reported in Info; at hand scale clay holds vertical walls).

Representation: a spherical height field r(direction) on a geodesic
(icosphere) mesh, so cuts are radial "topography" on the ball (no undercuts).

Units: mm, mm/s, N, g, seconds. The ball is centred on the world origin.

INPUTS (all optional, sensible defaults)
  Start         button  start the live simulation (ball spins, tools and balls act)
  Stop          button  pause it
  Reset         button  clean slate (changing any physical parameter also resets)
  SimSpeed      float   simulated seconds per real second (default 1 = real time)
  BallRadius    float   mm (default 40)
  Resolution    int     icosphere level 3..7 (default 6 = 40 962 vertices)
  Water         float   water content % (default 32)
  PlasticLimit  float   % (default 22)
  LiquidLimit   float   % (default 45)
  Density       float   kg/m3 (default 1900)
  ToolType      list    0/loop, 1/ball, 2/knife, 3/hammer  (names or numbers)
  ToolRadius    list    mm (ball radius, loop radius, blade half-width, hammer face)
  ToolSpeed     list    mm/s  (stroke speed; impact speed for hammers)
  ToolForce     list    N     (hand force for pressing tools)
  ToolDepth     list    mm    (if > 0 overrides the force: fixed depth)
  ToolMass      list    g     (hammer mass)
  ToolStart     list    Point3d  start of stroke / impact point
  ToolEnd       list    Point3d  end of stroke (great-circle path)
  ToolPath      list    Curve    optional: tool follows the curve (projected)
  ToolStartTime list    s
  ToolHold      list    s  hold time for a tool pressed at one point (trims while spinning)
  RotationSpeed float   rpm (default 10, 0 = no rotation)
  RotationAxis  Vector  spin axis through the origin (default Z)
  BallCount     int     number of metal balls fired one after another (default 10)
  BallLoop      bool    keep firing balls forever (default True)
  BallDiameter  float   mm (default 6)
  BallDensity   float   kg/m3 (default 7850 = steel)
  BallSpeedMin  float   m/s (default 4)
  BallSpeedMax  float   m/s (default 15)
  BallAngleMin  float   deg from the surface normal (0 = head-on) (default 0)
  BallAngleMax  float   deg (default 60)
  BallInterval  float   s between one ball's impact and the next launch (default 0.6)
  BallStartTime float   s (default 0.5)
  RandomTools   int     extra random tool strokes / mallet blows (default 3)
  Seed          int     random seed
  ContourMode   int     0 = radial topography (iso-radius), 1 = horizontal Z slices
  ContourStep   float   mm (default 0.5)

OUTPUTS
  Clay      Mesh, coloured (blue = carved, clay = untouched, red = pushed up)
  Contours  topographic contour curves
  Tools     tool bodies at the current time + their paths
  Projectiles  the metal ball currently in flight + its trajectory
  Deviation per-vertex radial deviation (mm)
  Info      material state, volumes, warnings
"""
from __future__ import division
import math
import random
import bisect

GRAV = 9.81
N_C = 5.7                    # bearing-capacity factor, rigid sphere on Tresca solid
KNIFE_HALF_ANGLE = math.radians(18.0)


# ---------------------------------------------------------------- vectors
def _norm(v):
    l = math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    if l < 1e-15:
        return (0.0, 0.0, 1.0)
    return (v[0] / l, v[1] / l, v[2] / l)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _add(a, b, s=1.0):
    return (a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s)


def _clamp(x, lo, hi):
    return lo if x < lo else (hi if x > hi else x)


def _cbrt(x):
    return x ** (1.0 / 3.0) if x > 0 else 0.0


def _any_perp(u):
    a = (1.0, 0.0, 0.0) if abs(u[0]) < 0.9 else (0.0, 1.0, 0.0)
    return _norm(_cross(u, a))


def _rotate(v, axis, ang):
    """Rodrigues rotation of v about unit axis."""
    c, s = math.cos(ang), math.sin(ang)
    d = _dot(axis, v)
    cr = _cross(axis, v)
    return (v[0] * c + cr[0] * s + axis[0] * d * (1 - c),
            v[1] * c + cr[1] * s + axis[1] * d * (1 - c),
            v[2] * c + cr[2] * s + axis[2] * d * (1 - c))


def great_circle(a, b, step=math.radians(3.0)):
    """Unit-vector samples along the shorter great circle from a to b."""
    a, b = _norm(a), _norm(b)
    ang = math.acos(_clamp(_dot(a, b), -1.0, 1.0))
    if ang < 1e-9:
        return [a]
    axis = _cross(a, b)
    axis = _norm(axis) if _dot(axis, axis) > 1e-18 else _any_perp(a)
    n = max(1, int(math.ceil(ang / step)))
    return [_norm(_rotate(a, axis, ang * k / n)) for k in range(n + 1)]


# ---------------------------------------------------------------- material
class ClayMaterial(object):
    """Undrained, rate-sensitive, rigid-plastic clay."""

    def __init__(self, water=32.0, plastic_limit=22.0, liquid_limit=45.0,
                 density=1900.0, rate_mu=0.10, ref_rate=1.0):
        self.w, self.PL, self.LL = water, plastic_limit, liquid_limit
        self.rho = density
        self.mu = rate_mu
        self.ref_rate = ref_rate
        self.LI = (water - plastic_limit) / max(1e-6, liquid_limit - plastic_limit)
        li = _clamp(self.LI, -0.4, 1.6)
        self.su0 = 2000.0 * 100.0 ** (1.0 - li)                     # Pa
        self.Hc = 3.85 * self.su0 / (self.rho * GRAV)                # m
        # yield slope: wet clay can't hold steep rims, stiff clay can
        self.yield_angle = math.radians(_clamp(78.0 - 45.0 * li, 22.0, 80.0))
        self.ductility = _clamp(0.15 + 0.45 * li, 0.05, 0.8)        # relaxation rate
        self.brittleness = _clamp((0.30 - li) / 0.45, 0.0, 1.0)      # tearing / crumbling
        self.backflow = _clamp(0.25 * li, 0.0, 0.35)                 # wet clay closes in behind

    def su(self, strain_rate):
        f = 1.0 + self.mu * math.log10(max(strain_rate, 1e-4) / self.ref_rate)
        return self.su0 * _clamp(f, 0.5, 3.0)

    def state(self):
        li = self.LI
        if li < 0.0:
            return "leather-hard / dry (crumbles)"
        if li < 0.25:
            return "stiff (crisp, tears)"
        if li < 0.6:
            return "firm (carving consistency)"
        if li < 0.95:
            return "soft (throwing consistency)"
        return "slurry (beyond liquid limit)"


# ---------------------------------------------------------------- tools
TOOL_TYPES = {
    # removal: fraction of displaced volume that leaves as chips
    # fwd: share pushed ahead (bow wave), rim: plastic-zone width factor
    0: dict(name="loop", removal=0.90, fwd=0.4, rim=1.0, profile="ball"),
    1: dict(name="ball", removal=0.00, fwd=1.0, rim=1.0, profile="ball"),
    2: dict(name="knife", removal=0.03, fwd=0.1, rim=0.7, profile="cone"),
    3: dict(name="hammer", removal=0.00, fwd=0.0, rim=1.3, profile="ball"),
}
TYPE_ALIASES = {"loop": 0, "wire": 0, "ribbon": 0, "trim": 0,
                "ball": 1, "stylus": 1, "modeling": 1, "modelling": 1, "burnish": 1,
                "knife": 2, "needle": 2, "blade": 2, "fettling": 2,
                "hammer": 3, "mallet": 3, "impact": 3, "paddle": 3, "hit": 3}


def parse_type(v):
    if v is None:
        return 1
    try:
        return int(_clamp(int(round(float(v))), 0, 3))
    except (TypeError, ValueError):
        return TYPE_ALIASES.get(str(v).strip().lower(), 1)


class Tool(object):
    """A hand tool held fixed in WORLD space. Stroke: great-circle / curve path.
    Path of zero length + hold > 0 = tool pressed and held (trims a spinning ball)."""

    def __init__(self, ttype, radius, speed, force, depth, mass, path_dirs, t0, R0, hold=0.0):
        self.type = ttype
        self.spec = TOOL_TYPES[ttype]
        self.name = self.spec["name"]
        self.rt = max(1e-4, radius)          # m
        self.v = max(1e-5, speed)            # m/s
        self.F = max(0.0, force)             # N
        self.depth = max(0.0, depth)         # m
        self.mass = max(1e-4, mass)          # kg
        self.t0 = max(0.0, t0)
        self.hold = max(0.0, hold)
        self.dirs = [_norm(d) for d in path_dirs] or [(0.0, 0.0, 1.0)]
        self.cum = [0.0]
        for i in range(1, len(self.dirs)):
            ang = math.acos(_clamp(_dot(self.dirs[i - 1], self.dirs[i]), -1.0, 1.0))
            self.cum.append(self.cum[-1] + ang * R0)
        self.L = self.cum[-1]
        self.is_impact = (ttype == 3) or (self.L < 1e-9 and self.hold <= 0)
        if self.is_impact:
            self.t_end = self.t0
        elif self.L < 1e-9:
            self.t_end = self.t0 + self.hold
        else:
            self.t_end = self.t0 + self.L / self.v
        self.done = False
        self.started = False
        self.acc = 0.0
        self.last_depth = 0.0
        self.last_world = self.dirs[0]
        self.last_m = _any_perp(self.dirs[0])
        self.buried = False

    def pose(self, s):
        if len(self.dirs) == 1:
            u = self.dirs[0]
            return u, _any_perp(u)
        s = _clamp(s, 0.0, self.L)
        i = bisect.bisect_right(self.cum, s) - 1
        i = int(_clamp(i, 0, len(self.dirs) - 2))
        seg = self.cum[i + 1] - self.cum[i]
        f = (s - self.cum[i]) / seg if seg > 0 else 0.0
        a, b = self.dirs[i], self.dirs[i + 1]
        u = _norm(_add(a, (b[0] - a[0], b[1] - a[1], b[2] - a[2]), f))
        d = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
        m = _add(d, u, -_dot(d, u))
        return u, _norm(m)

    def world_dir(self, t):
        if self.L < 1e-9:
            return self.dirs[0]
        return self.pose((t - self.t0) * self.v)[0]


def random_tools(n, seed, R0, base_radius, speed, force, mass_kg):
    rng = random.Random(seed)
    tools = []
    t = 0.0
    for k in range(n):
        ttype = rng.choice([0, 1, 1, 2, 3])
        z = rng.uniform(-0.85, 0.95)
        ph = rng.uniform(0, 2 * math.pi)
        rr = math.sqrt(1 - z * z)
        u = (rr * math.cos(ph), rr * math.sin(ph), z)
        if ttype == 3:
            dirs = [u]
            rt = base_radius * rng.uniform(2.0, 3.5)
            v = rng.uniform(0.8, 2.0)               # m/s mallet blow
        else:
            m = _rotate(_any_perp(u), u, rng.uniform(0, 2 * math.pi))
            length = rng.uniform(0.5, 1.4)          # radians of arc
            curl = rng.uniform(-1.2, 1.2)
            dirs = [u]
            nseg = 30
            for _ in range(nseg):
                axis = _norm(_cross(u, m))
                u2 = _norm(_rotate(u, axis, length / nseg))
                m = _rotate(m, axis, length / nseg)
                m = _norm(_add(m, u2, -_dot(m, u2)))
                m = _norm(_rotate(m, u2, curl * length / nseg))
                u = u2
                dirs.append(u)
            rt = base_radius * rng.uniform(0.6, 1.5)
            v = speed * rng.uniform(0.5, 2.0)
        f = force * rng.uniform(0.6, 1.8)
        tools.append(Tool(ttype, rt, v, f, 0.0, mass_kg, dirs, t, R0))
        t += rng.uniform(0.4, 1.2)
    return tools


# ---------------------------------------------------------------- projectiles
STEEL_DENSITY = 7850.0
CD_SPHERE = 0.6          # inertial (drag) coefficient of a sphere in clay


class Projectile(object):
    """A small metal ball fired at the clay along a straight line (world frame)."""

    def __init__(self, target_dir, incidence, azimuth, speed, diameter, density, t_launch, R0):
        n = _norm(target_dir)
        tdir = _rotate(_any_perp(n), n, azimuth)
        # flight direction: towards the surface, tilted 'incidence' from the normal
        self.d = _norm(_add(_add((0, 0, 0), n, -math.cos(incidence)), tdir, math.sin(incidence)))
        self.rp = 0.5 * diameter
        self.mass = density * 4.0 / 3.0 * math.pi * self.rp ** 3
        self.v = speed
        self.incidence = incidence
        self.target = (n[0] * R0, n[1] * R0, n[2] * R0)
        self.spawn_dist = 2.5 * R0
        self.spawn = _add(self.target, self.d, -self.spawn_dist)
        self.t_launch = t_launch
        self.t_hit = t_launch + max(0.0, self.spawn_dist - self.rp) / speed
        self.done = False
        self.depth = 0.0
        self.through = False
        self.hit_world = self.target

    def world_pos(self, t):
        s = (t - self.t_launch) * self.v
        return _add(self.spawn, self.d, s)


def make_projectiles(count, seed, R0, diameter, density, vmin, vmax, amin, amax, interval, t_start):
    rng = random.Random(seed * 7 + 13)
    out = []
    t = t_start
    for _ in range(count):
        z = rng.uniform(-1.0, 1.0)
        ph = rng.uniform(0, 2 * math.pi)
        rr = math.sqrt(max(0.0, 1 - z * z))
        p = Projectile((rr * math.cos(ph), rr * math.sin(ph), z),
                       math.radians(rng.uniform(amin, amax)), rng.uniform(0, 2 * math.pi),
                       rng.uniform(min(vmin, vmax), max(vmin, vmax)), diameter, density, t, R0)
        out.append(p)
        t = p.t_hit + interval          # next ball is fired once this one has hit
    return out


# ---------------------------------------------------------------- mesh
def icosphere(level):
    t = (1.0 + math.sqrt(5.0)) / 2.0
    verts = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t),
             (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    verts = [_norm(v) for v in verts]
    faces = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4),
             (11, 10, 2), (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8),
             (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    for _ in range(level):
        cache = {}
        nf = []

        def mid(a, b):
            key = (a, b) if a < b else (b, a)
            idx = cache.get(key)
            if idx is None:
                va, vb = verts[a], verts[b]
                verts.append(_norm(((va[0] + vb[0]) * .5, (va[1] + vb[1]) * .5, (va[2] + vb[2]) * .5)))
                idx = len(verts) - 1
                cache[key] = idx
            return idx
        for a, b, c in faces:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            nf.extend([(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)])
        faces = nf
    return verts, faces


class SphereGrid(object):
    """Geodesic grid: directions, solid angles, neighbours, spatial hash."""

    def __init__(self, level):
        self.dirs, self.faces = icosphere(level)
        n = len(self.dirs)
        omega = [0.0] * n
        nbr = [set() for _ in range(n)]
        for a, b, c in self.faces:
            A, B, C = self.dirs[a], self.dirs[b], self.dirs[c]
            num = abs(_dot(A, _cross(B, C)))
            den = 1.0 + _dot(A, B) + _dot(B, C) + _dot(C, A)
            om = 2.0 * math.atan2(num, den)
            for i in (a, b, c):
                omega[i] += om / 3.0
            nbr[a].update((b, c))
            nbr[b].update((a, c))
            nbr[c].update((a, b))
        s = 4.0 * math.pi / sum(omega)
        self.omega = [o * s for o in omega]
        self.nbr = [sorted(x) for x in nbr]
        self.nang = [[math.acos(_clamp(_dot(self.dirs[i], self.dirs[j]), -1.0, 1.0))
                      for j in self.nbr[i]] for i in range(n)]
        tot = sum(sum(x) for x in self.nang)
        cnt = sum(len(x) for x in self.nang)
        self.edge_ang = tot / cnt
        # spatial hash on the unit sphere
        self.h = max(0.02, 2.5 * self.edge_ang)
        self.cells = {}
        for i, d in enumerate(self.dirs):
            key = (int(math.floor(d[0] / self.h)), int(math.floor(d[1] / self.h)),
                   int(math.floor(d[2] / self.h)))
            self.cells.setdefault(key, []).append(i)

    def query(self, u, ang):
        """Vertices within angular distance ang of unit vector u -> (idx, cos)."""
        ang = min(ang, math.pi)
        cosmin = math.cos(ang)
        if ang > 1.2:
            return [(i, _dot(u, d)) for i, d in enumerate(self.dirs) if _dot(u, d) >= cosmin]
        chord = 2.0 * math.sin(ang / 2.0)
        h = self.h
        k = int(chord / h) + 1
        cx, cy, cz = int(math.floor(u[0] / h)), int(math.floor(u[1] / h)), int(math.floor(u[2] / h))
        out = []
        dirs = self.dirs
        cells = self.cells
        for ix in range(cx - k, cx + k + 1):
            for iy in range(cy - k, cy + k + 1):
                for iz in range(cz - k, cz + k + 1):
                    lst = cells.get((ix, iy, iz))
                    if not lst:
                        continue
                    for i in lst:
                        d = dirs[i]
                        c = u[0] * d[0] + u[1] * d[1] + u[2] * d[2]
                        if c >= cosmin:
                            out.append((i, c))
        return out


class BallLauncher(object):
    """Fires metal balls one after another: the next one is launched `interval`
    seconds after the previous one hits. endless=True -> forever."""

    def __init__(self, count, endless, seed, R0, diameter, density, vmin, vmax, amin, amax,
                 interval, t_start):
        self.count, self.endless = count, endless
        self.rng = random.Random(seed * 7 + 13)
        self.R0, self.diameter, self.density = R0, diameter, density
        self.vmin, self.vmax = min(vmin, vmax), max(vmin, vmax)
        self.amin, self.amax = min(amin, amax), max(amin, amax)
        self.interval, self.t_start = max(0.0, interval), t_start
        self.fired = 0

    def can_fire(self):
        return self.endless or self.fired < self.count

    def fire(self, t_launch):
        rng = self.rng
        z = rng.uniform(-1.0, 1.0)
        ph = rng.uniform(0, 2 * math.pi)
        rr = math.sqrt(max(0.0, 1 - z * z))
        self.fired += 1
        return Projectile((rr * math.cos(ph), rr * math.sin(ph), z),
                          math.radians(rng.uniform(self.amin, self.amax)), rng.uniform(0, 2 * math.pi),
                          rng.uniform(self.vmin, self.vmax), self.diameter, self.density, t_launch, self.R0)


# ---------------------------------------------------------------- simulation
class ClaySim(object):
    """State lives in the clay's BODY frame; the ball spins about `axis` at `omega`
    (rad/s) so world-fixed tools and projectiles are mapped into it."""

    def __init__(self, R0, level, clay, tools, seed=0, projectiles=None,
                 axis=(0.0, 0.0, 1.0), omega=0.0, launcher=None):
        self.R0 = R0
        self.g = SphereGrid(level)
        self.clay = clay
        self.tools = tools
        self.projectiles = projectiles or []
        self.launcher = launcher
        self.dirty = set()             # vertices changed since the display last looked
        self.axis = _norm(axis)
        self.omega = omega
        n = len(self.g.dirs)
        self.r = [R0] * n
        self.strain = [0.0] * n
        self.t = 0.0
        self.removed = 0.0
        self.rng = random.Random(seed + 7919)
        self.V0 = self.volume()
        self.rmin = 0.05 * R0
        self.edge_len = self.g.edge_ang * R0
        self.warnings = set()
        self.substeps = 0

    # --- frames
    def angle(self, t):
        return self.omega * t

    def to_body(self, v, t):
        return _rotate(v, self.axis, -self.angle(t)) if self.omega else v

    def to_world(self, v, t):
        return _rotate(v, self.axis, self.angle(t)) if self.omega else v

    # --- bookkeeping
    def volume(self):
        om, r = self.g.omega, self.r
        return sum(om[i] * r[i] ** 3 for i in range(len(r))) / 3.0

    def _add_volume(self, i, dv):
        q = self.r[i] ** 3 + 3.0 * dv / self.g.omega[i]
        self.r[i] = max(self.rmin, _cbrt(q))
        self.dirty.add(i)

    def sample_radius(self, u, ang):
        pts = self.g.query(u, max(ang, 1.5 * self.g.edge_ang))
        if not pts:
            return self.R0
        return sum(self.r[i] for i, _ in pts) / len(pts)

    def nearest_radius(self, u):
        pts = self.g.query(u, 1.2 * self.g.edge_ang)
        if not pts:
            return self.R0
        return self.r[max(pts, key=lambda x: x[1])[0]]

    # --- time stepping
    def _feed_balls(self):
        L = self.launcher
        if L is None or not L.can_fire():
            return
        if any(not p.done for p in self.projectiles):
            return
        last = self.projectiles[-1] if self.projectiles else None
        t_launch = L.t_start if last is None else last.t_hit + L.interval
        self.projectiles.append(L.fire(t_launch))
        if len(self.projectiles) > 40:            # keep memory bounded when endless
            self.projectiles = self.projectiles[-40:]

    def advance(self, t_target, max_substeps=400000):
        t_target = max(0.0, t_target)
        eps = 1e-12
        while self.t < t_target - eps:
            self._feed_balls()
            dt = min(t_target - self.t, 0.02)
            for tl in self.tools:
                if tl.t0 > self.t + eps:
                    dt = min(dt, tl.t0 - self.t)
            for p in self.projectiles:
                if not p.done and p.t_hit > self.t + eps:
                    dt = min(dt, p.t_hit - self.t)
            dt = max(dt, 1e-6)
            t_new = self.t + dt
            for tl in self.tools:
                if tl.done or tl.t0 > t_new + eps:
                    continue
                if tl.is_impact:
                    u = self.to_body(tl.dirs[0], tl.t0)
                    tl.last_world = tl.dirs[0]
                    self.carve(tl, u, _any_perp(u), tl.v, moving=False)
                    tl.done = True
                    continue
                ta, tb = max(self.t, tl.t0), min(t_new, tl.t_end)
                self.sweep(tl, ta, tb)
                if tb >= tl.t_end - eps:
                    tl.done = True
            for p in self.projectiles:
                if not p.done and p.t_hit <= t_new + eps:
                    self.projectile_hit(p)
                    p.done = True
            self.t = t_new
            if self.substeps > max_substeps:
                self.warnings.add("substep limit reached - lower resolution or time")
                break

    def sweep(self, tl, ta, tb):
        """Move a tool from time ta to tb relative to the (possibly spinning) clay."""
        def body(tt):
            return self.to_body(tl.world_dir(tt), tt)
        a_est = max(self.edge_len, 0.5 * tl.rt)
        ds_max = max(0.35 * a_est, 0.6 * self.edge_len)
        u_prev = body(ta)
        if not tl.started:
            u2 = body(ta + 1e-3)
            d = (u2[0] - u_prev[0], u2[1] - u_prev[1], u2[2] - u_prev[2])
            m = _add(d, u_prev, -_dot(d, u_prev))
            if _dot(m, m) > 1e-24:
                tl.last_m = _norm(m)
            tl.last_world = tl.world_dir(ta)
            self.carve(tl, u_prev, tl.last_m, tl.v, moving=True)
            tl.started = True
        if tb <= ta:
            return
        u_end = body(tb)
        dist = math.acos(_clamp(_dot(u_prev, u_end), -1.0, 1.0)) * self.R0
        if tl.L > 0:                      # curved strokes: path length >= chord
            dist = max(dist, (tb - ta) * tl.v)
        if dist <= 0:
            return
        v_rel = max(dist / (tb - ta), 1e-4)
        # carve at fixed distance intervals (independent of the time step)
        acc = tl.acc + dist
        n = int(acc / ds_max)
        first = ds_max - tl.acc           # distance into this window of the first carve
        tl.acc = acc - n * ds_max
        for k in range(n):
            f = _clamp((first + k * ds_max) / dist, 0.0, 1.0)
            tk = ta + (tb - ta) * f
            uk = body(tk)
            d = (uk[0] - u_prev[0], uk[1] - u_prev[1], uk[2] - u_prev[2])
            m = _add(d, uk, -_dot(d, uk))
            if _dot(m, m) > 1e-24:
                tl.last_m = _norm(m)
            tl.last_world = tl.world_dir(tk)
            self.carve(tl, uk, tl.last_m, v_rel, moving=True)
            u_prev = uk

    # --- contact mechanics
    def _tool_bottom(self, tl, param, cs, sn):
        """Radius of the tool's lower surface along a ray (None if the ray misses).
        param = sphere-centre radius (ball/loop/hammer) or tip radius (knife)."""
        if tl.spec["profile"] == "cone":
            return param * cs + param * sn / math.tan(KNIFE_HALF_ANGLE)
        disc = tl.rt * tl.rt - (param * sn) ** 2
        if disc <= 0:
            return None
        return param * cs - math.sqrt(disc)

    def _bearing_area(self, tl, param, cands):
        """Projected area of clay actually touching the tool (front half if moving)."""
        r, om = self.r, self.g.omega
        soft = 0.5 * self.edge_len
        A = 0.0
        for i, cs, sn, front in cands:
            if not front:
                continue
            tb = self._tool_bottom(tl, param, cs, sn)
            if tb is None or r[i] <= tb:
                continue
            A += om[i] * r[i] * r[i] * cs * min(1.0, (r[i] - tb) / soft)
        return A

    @staticmethod
    def _n_c(rad, d):
        # bearing factor: 5.7 at the surface -> ~9 for deep penetration (Skempton)
        return N_C + 3.3 * _clamp(d / (4.0 * rad), 0.0, 1.0)

    def carve(self, tl, u, m, speed, moving, relax_scale=1.0):
        self.substeps += 1
        g, R0, clay = self.g, self.R0, self.clay
        rt = tl.rt
        spec = tl.spec
        cone = spec["profile"] == "cone"
        r, om = self.r, g.omega
        su = clay.su(speed / rt)
        q_ang = (rt * 1.05 + self.edge_len) / (0.85 * R0)
        cands = []
        r_top = 0.0
        heights = []
        for i, cs in g.query(u, q_ang):
            cs = _clamp(cs, -1.0, 1.0)
            sn = math.sqrt(max(0.0, 1.0 - cs * cs))
            front = True
            if moving:
                off = _add(g.dirs[i], u, -cs)
                front = _dot(off, m) >= -0.15 * sn
            cands.append((i, cs, sn, front))
            heights.append(r[i] * cs)
            if r[i] * cs > r_top:
                r_top = r[i] * cs
        if not cands:
            return
        heights.sort()
        ridge = r_top - heights[len(heights) // 2]   # how far ridges stand above the local surface
        # ------------------------------------------------ 1. where does the tool settle?
        if cone:
            top = r_top
            dmax = rt / math.tan(KNIFE_HALF_ANGLE)
        else:
            top = r_top + rt
            dmax = (3.0 if tl.type == 3 else 1.0) * rt
        dmax += ridge                            # max depth counts from the local surface
        if tl.depth > 0:                         # guided tool: fixed depth below the ball
            param = (R0 - tl.depth) + (0.0 if cone else rt)
        elif tl.type == 3:                       # blow: 1/2 m v^2 = int N_c s_u A dz
            E = 0.5 * tl.mass * tl.v * tl.v
            dz = max(0.25 * self.edge_len, dmax / 400.0)
            W, z, A_prev = 0.0, 0.0, 0.0
            while W < E and z < dmax:
                z += dz
                A = self._bearing_area(tl, top - z, cands)
                W += self._n_c(rt, z) * su * 0.5 * (A + A_prev) * dz
                A_prev = A
            if W < E:
                tl.buried = True
            param = top - z
        elif tl.F > 0:                           # pressed tool: F = N_c s_u A(z)
            lo, hi = top - dmax, top
            if self._n_c(rt, dmax) * su * self._bearing_area(tl, lo, cands) < tl.F:
                tl.buried = True
                param = lo
            else:
                for _ in range(28):
                    mid = 0.5 * (lo + hi)
                    if self._n_c(rt, top - mid) * su * self._bearing_area(tl, mid, cands) < tl.F:
                        hi = mid
                    else:
                        lo = mid
                param = 0.5 * (lo + hi)
        else:
            return
        bottom = param if cone else param - rt
        # ------------------------------------------------ 2. cut the tool volume
        cut_total, cut_ang, r_hit = 0.0, 0.0, bottom
        for i, cs, sn, front in cands:
            t_low = self._tool_bottom(tl, param, cs, sn)
            if t_low is None:
                continue
            ri = r[i]
            if ri > t_low:
                if ri > r_hit:
                    r_hit = ri
                t_low = max(t_low, self.rmin)
                dv = om[i] * (ri ** 3 - t_low ** 3) / 3.0
                if dv <= 0:
                    continue
                r[i] = t_low
                self.dirty.add(i)
                cut_total += dv
                self.strain[i] += ri - t_low
                a = math.acos(cs)
                if a > cut_ang:
                    cut_ang = a
        d = max(0.0, r_hit - bottom)
        tl.last_depth = d
        if cut_total <= 0:
            return
        # ------------------------------------------------ 3. chips vs displaced clay
        removal = spec["removal"]
        if removal > 0:
            # wet clay smears on the wire, dry clay crumbles off it
            removal = _clamp(removal * (1.05 - 0.25 * max(0.0, clay.LI)), 0.0, 0.98)
        keep = cut_total * (1.0 - removal)
        self.removed += cut_total - keep
        if cone:
            a_contact = d * math.tan(KNIFE_HALF_ANGLE)
        else:
            a_contact = math.sqrt(max(0.0, 2 * rt * d - d * d)) if d < rt else rt
        a_contact = max(a_contact, cut_ang * R0)
        width = spec["rim"] * a_contact
        iters = 2
        if not moving:
            # deep indentation = cavity expansion: heave spreads ~ with depth
            width += d
            iters = 6
        self.deposit(u, m if moving else None, keep, max(cut_ang, 0.5 * g.edge_ang),
                     width, spec["fwd"], relax_scale, iters)

    def deposit(self, u, m, volume, inner, width, fwd, relax_scale=1.0, iterations=2):
        """Push displaced (incompressible) clay into the plastic zone around a contact."""
        if volume <= 0:
            return
        g, clay, r = self.g, self.clay, self.r
        width = max(width * (1.0 + 0.6 * max(0.0, clay.LI)), 2.0 * self.edge_len)
        outer = inner + width / self.R0
        back, brit = clay.backflow, clay.brittleness
        weights, wsum = [], 0.0
        for j, cs in g.query(u, outer):
            a = math.acos(_clamp(cs, -1.0, 1.0))
            if a <= inner or a > outer:
                continue
            s = (a - inner) / (outer - inner)
            f = (1.0 - s) ** 2
            if m is not None:
                off = _norm(_add(g.dirs[j], u, -cs))
                cphi = _dot(off, m)
                sphi2 = 1.0 - cphi * cphi
                if cphi >= 0:
                    f *= sphi2 + 2.0 * fwd * cphi * cphi
                else:
                    f *= sphi2 + back * cphi * cphi
            if brit > 0:
                f *= max(0.0, 1.0 + brit * 0.9 * (2.0 * self.rng.random() - 1.0))
            if f > 0:
                weights.append((j, f))
                wsum += f
        if wsum <= 0:
            self.removed += volume
            return
        for j, f in weights:
            r0 = r[j]
            self._add_volume(j, volume * f / wsum)
            self.strain[j] += r[j] - r0
        self.relax(u, outer + 2.0 * g.edge_ang, iterations=iterations, scale=relax_scale)

    def projectile_hit(self, p):
        """Steel ball penetration (Poncelet): m v dv/dz = -(N_c s_u + 1/2 Cd rho v^2) A(z)."""
        self.substeps += 1
        g, clay, R0 = self.g, self.clay, self.R0
        t = p.t_hit
        d = self.to_body(p.d, t)
        spawn = self.to_body(p.spawn, t)
        rp = p.rp
        # 1. find first contact: march the ball centre along its line
        step = max(0.25 * rp, 0.3 * self.edge_len)
        s, s_contact = 0.0, None
        s_max = p.spawn_dist + 2.0 * R0
        while s < s_max:
            P = _add(spawn, d, s)
            dist = math.sqrt(_dot(P, P))
            if dist < 1e-9:
                break
            if dist - rp <= self.nearest_radius(_norm(P)):
                s_contact = s
                break
            s += step
        if s_contact is None:
            p.depth = 0.0
            return
        # 2. penetration depth along the flight line
        v2 = p.v * p.v
        z, dz = 0.0, max(rp / 25.0, 1e-5)
        P0 = _add(spawn, d, s_contact)
        z_max = max(0.0, math.sqrt(_dot(P0, P0)) - 2.5 * rp)   # stop short of the centre
        while v2 > 0 and z < z_max:
            a2 = 2 * rp * z - z * z if z < rp else rp * rp
            A = math.pi * max(a2, 0.0)
            v = math.sqrt(v2)
            res = (self._n_c(rp, z) * clay.su(v / rp) + 0.5 * CD_SPHERE * clay.rho * v2) * A
            v2 -= 2.0 * res * dz / p.mass
            z += dz
        p.depth = z
        p.through = z >= z_max
        if p.through:
            self.warnings.add("a projectile reached the centre - lower BallSpeed or use stiffer clay")
        # 3. carve the swept sphere (the ball leaves; the hole stays)
        cut_total, u_e = 0.0, _norm(P0)
        cut_ang = 0.0
        r, om = self.r, g.omega
        nsteps = max(1, int(math.ceil(z / (rp / 3.0))))
        for k in range(nsteps + 1):
            # ball front starts touching at s_contact; centre advances z beyond it
            P = _add(P0, d, z * k / nsteps)
            dist = math.sqrt(_dot(P, P))
            if dist < 2.0 * rp:
                continue
            uP = (P[0] / dist, P[1] / dist, P[2] / dist)
            ang = math.asin(_clamp(rp / dist, 0.0, 1.0)) + g.edge_ang
            for i, cs in g.query(uP, ang):
                n = g.dirs[i]
                b = _dot(n, P)
                disc = rp * rp - (dist * dist - b * b)
                if disc <= 0:
                    continue
                t_low = max(b - math.sqrt(disc), self.rmin)
                ri = r[i]
                if ri > t_low:
                    cut_total += om[i] * (ri ** 3 - t_low ** 3) / 3.0
                    r[i] = t_low
                    self.dirty.add(i)
                    self.strain[i] += ri - t_low
                    a = math.acos(_clamp(_dot(n, u_e), -1.0, 1.0))
                    if a > cut_ang:
                        cut_ang = a
        p.hit_world = self.to_world(_add((0, 0, 0), P0, 1.0), t)
        # 4. displaced clay forms a raised rim, thrown downrange at oblique incidence
        tang = _add(d, u_e, -_dot(d, u_e))
        m = _norm(tang) if _dot(tang, tang) > 1e-12 else None
        fwd = 1.5 * math.sin(p.incidence)
        # cavity expansion: the heave zone grows with penetration depth
        self.deposit(u_e, m, cut_total, max(cut_ang, 0.5 * g.edge_ang), 1.3 * rp + z, fwd,
                     1.0, 6)

    def relax(self, u, ang, iterations=2, scale=1.0):
        """Mass-conserving Bingham-type relaxation of slopes above the yield slope."""
        g, clay = self.g, self.clay
        region = [i for i, _ in g.query(u, ang)]
        inreg = set(region)
        tanc = math.tan(clay.yield_angle)
        alpha = 0.5 * clay.ductility * _clamp(scale, 0.0, 1.0)
        r, om, R0 = self.r, g.omega, self.R0
        for _ in range(iterations):
            dvol = {}
            for i in region:
                nb = g.nbr[i]
                na = g.nang[i]
                ri = r[i]
                for k in range(len(nb)):
                    j = nb[k]
                    if j < i and j in inreg:
                        continue
                    dr = ri - r[j]
                    excess = abs(dr) - na[k] * R0 * tanc
                    if excess <= 0:
                        continue
                    hi, lo = (i, j) if dr > 0 else (j, i)
                    dv = alpha * 0.5 * excess * min(om[i], om[j]) * r[hi] * r[hi] / 3.0
                    dvol[hi] = dvol.get(hi, 0.0) - dv
                    dvol[lo] = dvol.get(lo, 0.0) + dv
            if not dvol:
                break
            for i, dv in dvol.items():
                self._add_volume(i, dv)

    # --- outputs (world frame)
    def positions(self, world=True):
        dirs = self.g.dirs
        if world and self.omega:
            th = self.angle(self.t)
            dirs = [_rotate(d, self.axis, th) for d in dirs]
        return [(d[0] * ri, d[1] * ri, d[2] * ri) for d, ri in zip(dirs, self.r)]

    def info(self):
        V = self.volume()
        c = self.clay
        lines = [
            "t = %.2f s   substeps = %d   rotation = %.1f rpm (%.0f deg turned)" % (
                self.t, self.substeps, self.omega * 60 / (2 * math.pi), math.degrees(self.angle(self.t))),
            "clay: w=%.1f%%  LI=%.2f  -> %s" % (c.w, c.LI, c.state()),
            "undrained strength s_u = %.1f kPa   yield slope = %.0f deg" % (c.su0 / 1000.0, math.degrees(c.yield_angle)),
            "self-weight critical height H_c = %.0f mm" % (c.Hc * 1000.0),
            "vertices = %d   grid spacing = %.2f mm" % (len(self.r), self.edge_len * 1000.0),
            "volume start = %.2f cm3   now = %.2f cm3   chips removed = %.3f cm3" % (self.V0 * 1e6, V * 1e6, self.removed * 1e6),
            "volume conservation error = %.2e %%" % (100.0 * (self.V0 - V - self.removed) / self.V0),
            "relief: min %.2f mm  max %+.2f mm" % ((min(self.r) - self.R0) * 1000.0, (max(self.r) - self.R0) * 1000.0),
        ]
        for k, tl in enumerate(self.tools):
            st = "done" if tl.done else ("active" if tl.t0 <= self.t else "waiting")
            lines.append("tool %d %-6s r=%.1fmm v=%.0fmm/s %s depth=%.2fmm %s%s" % (
                k, tl.name, tl.rt * 1000, tl.v * 1000,
                ("m=%.0fg" % (tl.mass * 1000)) if tl.type == 3 else ("F=%.1fN" % tl.F if tl.depth <= 0 else "fixed"),
                tl.last_depth * 1000, st, ("  (max depth: clay too soft for this force/energy)" if tl.buried else "")))
        fired = self.launcher.fired if self.launcher else len(self.projectiles)
        if fired:
            lines.append("metal balls fired: %d" % fired)
        first = fired - len(self.projectiles)
        for k, p in list(enumerate(self.projectiles))[-8:]:
            st = ("hit, hole %.1f mm deep" % (p.depth * 1000)) if p.done else (
                "in flight" if p.t_launch <= self.t else "waiting (fires at %.2fs)" % p.t_launch)
            lines.append("ball %d  d=%.1fmm m=%.2fg v=%.1fm/s angle=%.0fdeg  %s" % (
                first + k, p.rp * 2000, p.mass * 1000, p.v, math.degrees(p.incidence), st))
        for w in sorted(self.warnings):
            lines.append("WARNING: " + w)
        return "\n".join(lines)


def marching_triangles(points, faces, values, levels):
    """Iso-line segments of a per-vertex scalar on a triangle mesh."""
    segs = []
    if not levels:
        return segs
    levels = sorted(levels)
    for a, b, c in faces:
        va, vb, vc = values[a], values[b], values[c]
        lo = min(va, vb, vc)
        hi = max(va, vb, vc)
        if hi - lo < 1e-15:
            continue
        k0 = bisect.bisect_left(levels, lo)
        k1 = bisect.bisect_right(levels, hi)
        for k in range(k0, k1):
            lv = levels[k]
            pts = []
            for (i, vi), (j, vj) in (((a, va), (b, vb)), ((b, vb), (c, vc)), ((c, vc), (a, va))):
                if (vi - lv) * (vj - lv) < 0:
                    f = (lv - vi) / (vj - vi)
                    pi, pj = points[i], points[j]
                    pts.append((pi[0] + (pj[0] - pi[0]) * f, pi[1] + (pj[1] - pi[1]) * f,
                                pi[2] + (pj[2] - pi[2]) * f))
            if len(pts) == 2:
                segs.append((lv, pts[0], pts[1]))
    return segs


def contour_polylines(points, faces, values, levels):
    """Iso-lines chained into polylines (lists of xyz) using shared mesh edges."""
    if not levels:
        return []
    levels = sorted(levels)
    pt = {}
    adj = {}

    def link(a, b):
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    for a, b, c in faces:
        va, vb, vc = values[a], values[b], values[c]
        lo = min(va, vb, vc)
        hi = max(va, vb, vc)
        if hi - lo < 1e-15:
            continue
        k0 = bisect.bisect_left(levels, lo)
        k1 = bisect.bisect_right(levels, hi)
        for k in range(k0, k1):
            lv = levels[k]
            keys = []
            for i, j in ((a, b), (b, c), (c, a)):
                vi, vj = values[i], values[j]
                if (vi - lv) * (vj - lv) < 0:
                    key = (i, j, k) if i < j else (j, i, k)
                    if key not in pt:
                        f = (lv - vi) / (vj - vi)
                        pi, pj = points[i], points[j]
                        pt[key] = (pi[0] + (pj[0] - pi[0]) * f, pi[1] + (pj[1] - pi[1]) * f,
                                   pi[2] + (pj[2] - pi[2]) * f)
                    keys.append(key)
            if len(keys) == 2:
                link(keys[0], keys[1])
    seen = set()
    lines = []
    # open chains first (start at ends), then closed loops
    order = [k for k, v in adj.items() if len(v) == 1] + list(adj.keys())
    for start in order:
        if start in seen:
            continue
        chain = [start]
        seen.add(start)
        prev, cur = None, start
        while True:
            nxt = [n for n in adj[cur] if n != prev and n not in seen]
            if not nxt:
                if len(chain) > 2 and start in adj[cur]:
                    chain.append(start)          # close loop
                break
            prev, cur = cur, nxt[0]
            seen.add(cur)
            chain.append(cur)
        if len(chain) >= 2:
            lines.append([pt[k] for k in chain])
    return lines


def contour_levels(values, base, step, n_max=400):
    lo, hi = min(values), max(values)
    if step <= 0 or hi - lo < 1e-12:
        return []
    k0 = int(math.floor((lo - base) / step - 0.5))
    k1 = int(math.ceil((hi - base) / step + 0.5))
    lv = [base + (k + 0.5) * step for k in range(k0, k1 + 1)]
    lv = [x for x in lv if lo < x < hi]
    if len(lv) > n_max:
        lv = lv[::int(math.ceil(len(lv) / n_max))]
    return lv


# =================================================================== GRASSHOPPER
# Real-time driver: Start -> the component re-schedules itself every frame and
# advances the simulation by the wall-clock time that passed (x SimSpeed).
# Any change to a physical parameter rebuilds a fresh, untouched ball.

FRAME_MS = 30            # target frame interval
MAX_STEP = 0.25          # max simulated seconds per frame (sim slows instead of lagging)


class _LiveState(object):
    def __init__(self, key, sim):
        self.key = key
        self.sim = sim
        self.mesh = None             # body-frame mesh, updated incrementally
        self.scale = 3.0             # colour scale (mm): fixed so colours stay stable
        self.contours = []           # body-frame radial contours
        self.contour_key = None
        self.contour_wall = 0.0
        self.contours_stale = True
        self.last_wall = None
        self.fps = 0.0


def _gh_main(G):
    import time as _time
    import Rhino.Geometry as rg
    import System.Drawing as sd
    import scriptcontext as sc
    import Grasshopper

    comp = G["ghenv"].Component
    cid = str(comp.InstanceGuid)

    def lst(name):
        v = G.get(name, None)
        if v is None:
            return []
        if isinstance(v, str) or hasattr(v, "X") or isinstance(v, (int, float, bool)):
            return [v]
        try:
            return [x for x in v if x is not None]
        except TypeError:
            return [v]

    def val(name, default):
        l = lst(name)
        return l[0] if l else default

    def pick(l, i, default):
        if not l:
            return default
        return l[min(i, len(l) - 1)]

    def to_pt(v):
        if hasattr(v, "X"):
            return rg.Point3d(v.X, v.Y, v.Z)
        try:
            xyz = [float(x) for x in str(v).replace("{", "").replace("}", "").split(",")]
            return rg.Point3d(xyz[0], xyz[1], xyz[2])
        except (ValueError, IndexError):
            return None

    # ------------------------------------------------------------ inputs
    start = bool(val("Start", False))
    stop = bool(val("Stop", False))
    reset = bool(val("Reset", False))
    speed = max(0.0, float(val("SimSpeed", 1.0)))
    R_mm = float(val("BallRadius", 40.0))
    level = int(_clamp(int(val("Resolution", 6)), 2, 7))
    water = float(val("Water", 32.0))
    PL = float(val("PlasticLimit", 22.0))
    LL = float(val("LiquidLimit", 45.0))
    rho = float(val("Density", 1900.0))
    rpm = float(val("RotationSpeed", 10.0))
    ax = to_pt(val("RotationAxis", "0,0,1"))
    axis = (ax.X, ax.Y, ax.Z) if ax is not None and ax.DistanceTo(rg.Point3d.Origin) > 1e-9 else (0.0, 0.0, 1.0)
    n_rand = int(val("RandomTools", 3))
    seed = int(val("Seed", 1))
    b_count = int(val("BallCount", 10))
    b_loop = bool(val("BallLoop", True))
    b_diam = float(val("BallDiameter", 6.0))
    b_dens = float(val("BallDensity", STEEL_DENSITY))
    b_vmin = float(val("BallSpeedMin", 4.0))
    b_vmax = float(val("BallSpeedMax", 15.0))
    b_amin = float(val("BallAngleMin", 0.0))
    b_amax = float(val("BallAngleMax", 60.0))
    b_int = float(val("BallInterval", 0.6))
    b_t0 = float(val("BallStartTime", 0.5))
    cmode = int(val("ContourMode", 0))
    cstep = float(val("ContourStep", 0.5))

    types = lst("ToolType")
    radii = [float(x) for x in lst("ToolRadius")]
    speeds = [float(x) for x in lst("ToolSpeed")]
    forces = [float(x) for x in lst("ToolForce")]
    depths = [float(x) for x in lst("ToolDepth")]
    masses = [float(x) for x in lst("ToolMass")]
    holds = [float(x) for x in lst("ToolHold")]
    starts = [q for q in (to_pt(x) for x in lst("ToolStart")) if q is not None]
    ends = [q for q in (to_pt(x) for x in lst("ToolEnd")) if q is not None]
    paths = lst("ToolPath")
    t0s = [float(x) for x in lst("ToolStartTime")]

    def pdata(p):
        return (round(p.X, 4), round(p.Y, 4), round(p.Z, 4))

    # everything that defines the physical scene -> change = clean slate
    key = repr((R_mm, level, water, PL, LL, rho, rpm, axis, n_rand, seed,
                b_count, b_loop, b_diam, b_dens, b_vmin, b_vmax, b_amin, b_amax, b_int, b_t0,
                [str(x) for x in types], radii, speeds, forces, depths, masses, holds,
                [pdata(p) for p in starts], [pdata(p) for p in ends],
                [str(c.GetLength()) + str(c.PointAtStart) + str(c.PointAtEnd) for c in paths], t0s))

    def build():
        R0 = R_mm / 1000.0
        clay = ClayMaterial(water, PL, LL, rho)
        tools = []
        n = max(len(starts), len(paths))
        for i in range(n):
            dirs = []
            crv = paths[i] if i < len(paths) else None
            if crv is not None:
                L = crv.GetLength()
                cnt = int(_clamp(L / max(0.5, R_mm * 0.02), 2, 400))
                ts = crv.DivideByCount(cnt, True)
                dirs = [_norm((p.X, p.Y, p.Z)) for p in (crv.PointAt(t) for t in ts)]
            elif i < len(starts):
                s = starts[i]
                e = ends[i] if i < len(ends) else None
                if e is None or s.DistanceTo(e) < 1e-6:
                    dirs = [_norm((s.X, s.Y, s.Z))]
                else:
                    dirs = great_circle((s.X, s.Y, s.Z), (e.X, e.Y, e.Z))
            ttype = parse_type(pick(types, i, 1))
            tools.append(Tool(
                ttype,
                pick(radii, i, 4.0) / 1000.0,
                pick(speeds, i, 1500.0 if ttype == 3 else 30.0) / 1000.0,
                pick(forces, i, 2.0),
                pick(depths, i, 0.0) / 1000.0,
                pick(masses, i, 150.0) / 1000.0,
                dirs,
                pick(t0s, i, 0.8 * i),
                R0,
                pick(holds, i, 0.0)))
        if n_rand > 0:
            tstart = max([tl.t_end for tl in tools] + [0.0])
            extra = random_tools(n_rand, seed, R0,
                                 pick(radii, 0, 4.0) / 1000.0,
                                 0.03 if (types and parse_type(types[0]) == 3) else pick(speeds, 0, 30.0) / 1000.0,
                                 pick(forces, 0, 2.0),
                                 pick(masses, 0, 150.0) / 1000.0)
            for tl in extra:
                tl.t0 += tstart
                tl.t_end += tstart
            tools.extend(extra)
        launcher = None
        if b_loop or b_count > 0:
            launcher = BallLauncher(max(0, b_count), b_loop, seed, R0, b_diam / 1000.0, b_dens,
                                    b_vmin, b_vmax, b_amin, _clamp(b_amax, 0.0, 85.0), b_int, b_t0)
        return ClaySim(R0, level, clay, tools, seed, [], axis, rpm * 2.0 * math.pi / 60.0, launcher)

    # ------------------------------------------------------------ state / controls
    store_key = "claysim_live_" + cid
    st = sc.sticky.get(store_key)
    run_key = "claysim_running_" + cid           # survives resets / parameter changes
    running = bool(sc.sticky.get(run_key, False))
    if start:
        running = True
    if stop:
        running = False
    sc.sticky[run_key] = running
    if reset or st is None or st.key != key:
        st = _LiveState(key, build())
        sc.sticky[store_key] = st
    sim = st.sim

    now = _time.time()
    _tm = {}
    _t0 = [_time.time()]

    def lap(name):
        t = _time.time()
        _tm[name] = (t - _t0[0]) * 1000.0
        _t0[0] = t
    lap("setup")
    if running:
        if st.last_wall is not None:
            dt_wall = now - st.last_wall
            if dt_wall > 0:
                st.fps = 0.8 * st.fps + 0.2 * (1.0 / dt_wall) if st.fps else 1.0 / dt_wall
            sim.advance(sim.t + min(dt_wall * speed, MAX_STEP))
        st.last_wall = now
    else:
        st.last_wall = None

    lap("physics")
    # ------------------------------------------------------------ clay mesh (incremental)
    R0 = sim.R0
    base = (196, 160, 128)

    def colour(dev_mm):
        f = _clamp(dev_mm / st.scale, -1.0, 1.0)
        if f < 0:
            tgt, f = (52, 84, 150), -f
        else:
            tgt = (205, 74, 50)
        f = f ** 0.7
        return sd.Color.FromArgb(int(base[0] + (tgt[0] - base[0]) * f),
                                 int(base[1] + (tgt[1] - base[1]) * f),
                                 int(base[2] + (tgt[2] - base[2]) * f))

    dirs = sim.g.dirs
    if st.mesh is None:
        m = rg.Mesh()
        for d, ri in zip(dirs, sim.r):
            k = ri * 1000.0
            m.Vertices.Add(d[0] * k, d[1] * k, d[2] * k)
        for a, b, c in sim.g.faces:
            m.Faces.AddFace(a, b, c)
        for ri in sim.r:
            m.VertexColors.Add(colour((ri - R0) * 1000.0))
        m.Normals.ComputeNormals()
        st.mesh = m
        sim.dirty.clear()
        st.contours_stale = True
    elif sim.dirty:
        dirty = list(sim.dirty)
        sim.dirty.clear()
        m = st.mesh
        for i in dirty:
            d, k = dirs[i], sim.r[i] * 1000.0
            m.Vertices.SetVertex(i, d[0] * k, d[1] * k, d[2] * k)
            m.VertexColors.SetColor(i, colour((sim.r[i] - R0) * 1000.0))
        m.Normals.ComputeNormals()
        st.contours_stale = True

    xf = rg.Transform.Rotation(sim.angle(sim.t), rg.Vector3d(*sim.axis), rg.Point3d.Origin)
    clay_out = st.mesh.DuplicateMesh()
    clay_out.Transform(xf)

    lap("mesh")
    # ------------------------------------------------------------ topographic contours
    curves = []
    if cstep > 0:
        if cmode == 1:
            # horizontal slices change as the ball turns: native, every frame
            ext = R_mm * 1.6
            curves = list(rg.Mesh.CreateContourCurves(clay_out, rg.Point3d(0, 0, -ext),
                                                      rg.Point3d(0, 0, ext), cstep, 0.01) or [])
        else:
            ckey = (cstep,)
            if st.contour_key != ckey:
                st.contours_stale = True
            # radial topography lives in the body frame: recompute only after carving,
            # at most once per second while running (instantly when stopped)
            if st.contours_stale and (not running or now - st.contour_wall > 1.0):
                pts = [(d[0] * ri * 1000.0, d[1] * ri * 1000.0, d[2] * ri * 1000.0)
                       for d, ri in zip(dirs, sim.r)]
                values = [ri * 1000.0 for ri in sim.r]
                polys = contour_polylines(pts, sim.g.faces, values, contour_levels(values, R_mm, cstep))
                st.contours = [rg.PolylineCurve([rg.Point3d(q[0], q[1], q[2]) for q in pl]) for pl in polys]
                st.contour_key = ckey
                st.contours_stale = False
                st.contour_wall = now
            for c in st.contours:
                c2 = c.DuplicateCurve()
                c2.Transform(xf)
                curves.append(c2)

    lap("contours")
    # ------------------------------------------------------------ hand tools (world frame)
    tool_geo = []
    for tl in sim.tools:
        if len(tl.dirs) > 1:
            k = R_mm * 1.002
            tool_geo.append(rg.PolylineCurve([rg.Point3d(d[0] * k, d[1] * k, d[2] * k) for d in tl.dirs]))
        if tl.is_impact:
            active = tl.done and sim.t - tl.t0 < 0.3
        else:
            active = tl.started and tl.t0 <= sim.t <= tl.t_end
        if not active:
            continue
        u = tl.last_world
        r_here = sim.sample_radius(sim.to_body(u, sim.t), 0.5 * tl.rt / R0)
        rt_mm = tl.rt * 1000.0
        if tl.spec["profile"] == "cone":
            tip = (r_here - tl.last_depth) * 1000.0
            apex = rg.Point3d(u[0] * tip, u[1] * tip, u[2] * tip)
            h = max(rt_mm / math.tan(KNIFE_HALF_ANGLE), 1.0)
            pl = rg.Plane(apex + rg.Vector3d(u[0], u[1], u[2]) * h, rg.Vector3d(-u[0], -u[1], -u[2]))
            tool_geo.append(rg.Cone(pl, h, rt_mm).ToBrep(True))
        else:
            cr = (r_here - tl.last_depth + tl.rt) * 1000.0
            tool_geo.append(rg.Sphere(rg.Point3d(u[0] * cr, u[1] * cr, u[2] * cr), rt_mm).ToBrep())

    # ------------------------------------------------------------ the metal ball in flight
    proj_geo = []
    for p in sim.projectiles:
        if p.t_launch <= sim.t < p.t_hit and not p.done:
            c = p.world_pos(sim.t)
            proj_geo.append(rg.Sphere(rg.Point3d(c[0] * 1000, c[1] * 1000, c[2] * 1000), p.rp * 1000).ToBrep())
            e = p.target
            proj_geo.append(rg.LineCurve(rg.Point3d(p.spawn[0] * 1000, p.spawn[1] * 1000, p.spawn[2] * 1000),
                                         rg.Point3d(e[0] * 1000, e[1] * 1000, e[2] * 1000)))

    lap("tools")
    # per-vertex numbers are heavy to hand to Grasshopper: only when paused
    dev = [] if running else [(ri - R0) * 1000.0 for ri in sim.r]
    status = ("RUNNING  %.0f fps  x%.2f speed" % (st.fps, speed)) if running else \
        "STOPPED - press Start (parameter changes reset the ball)"
    info = status + "\n" + sim.info()
    lap("info")
    info += "\nframe ms: " + "  ".join("%s %.0f" % (k, v) for k, v in
                                       sorted(_tm.items(), key=lambda kv: -kv[1]))

    # ------------------------------------------------------------ next frame
    if running:
        doc = comp.OnPingDocument()
        if doc is not None:
            def _tick(d, c=comp):
                c.ExpireSolution(False)
            cb = Grasshopper.Kernel.GH_Document.GH_ScheduleDelegate(_tick)
            sc.sticky[store_key + "_cb"] = cb          # keep the delegate alive
            doc.ScheduleSolution(FRAME_MS, cb)

    return clay_out, curves, tool_geo, proj_geo, dev, info


try:
    ghenv  # noqa: F821  (defined inside Grasshopper)
    _IN_GH = True
except NameError:
    _IN_GH = False

if _IN_GH:
    Clay, Contours, Tools, Projectiles, Deviation, Info = _gh_main(globals())
