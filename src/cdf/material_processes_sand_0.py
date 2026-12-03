import json, math
import Rhino.Geometry as rg

def plate(Width, Depth, Sand_Amount, Movement_Speed, Movement_Distance, Hole_Count, Hole_Shape, Hole_Size, Grain_Size, Border, Surface_Angle, Repose, Grid, Rotation_Angle, Rotation_Speed, Movement_Curve):
    import math
    import Rhino.Geometry as rg
    # All lengths mm; speed mm/s; sand volume litres. Simplified drainage model.
    w,d=float(Width),float(Depth)
    res=float(Grid); nx=max(2,int(math.ceil(w/res))); ny=max(2,int(math.ceil(d/res)))
    dx=w/nx; dy=d/ny; n=nx*ny; area=dx*dy
    initial=float(Sand_Amount)*1e6/(w*d)
    speed=max(.1,float(Movement_Speed)); travel=max(0,float(Movement_Distance))
    count=int(Hole_Count); shape=int(Hole_Shape); size=float(Hole_Size); grain=float(Grain_Size)
    margin=float(Border); tilt=math.tan(math.radians(float(Surface_Angle)))
    slope=math.tan(math.radians(float(Repose)))
    # Holes distributed across the usable plate, with a mixed pattern option.
    cols=max(1,int(math.ceil(math.sqrt(count*w/d)))); rows=int(math.ceil(count/float(cols)))
    centers=[]
    for k in range(count):
        x=margin+(w-2*margin)*(k%cols+.5)/cols
        y=margin+(d-2*margin)*(k//cols+.5)/rows
        typ=k%3 if shape==3 else shape
        centers.append((x,y,typ))
    def inside(x,y,cx,cy,typ):
        a=x-cx; b=y-cy; r=size*.5
        if typ==0: return abs(a)<=r and abs(b)<=r
        if typ==1: return abs(a)<=r*1.6 and abs(b)<=r*.32
        if typ==2: return abs(a)<=r*1.8 and abs(b-r*.65*math.sin(a/max(r,.1)*1.6))<=r*.30
        return a*a+b*b<=r*r
    
    import json
    gap=max(80.0,initial*3+abs(w*tilt)+20)
    base=[rg.PolylineCurve([rg.Point3d(0,0,z),rg.Point3d(w,0,z+w*t),rg.Point3d(w,d,z+w*t),rg.Point3d(0,d,z),rg.Point3d(0,0,z)]) for z,t in ((0,0),(gap,tilt))]
    paths=[]
    for cx,cy,typ in centers:
        cx+=0
        # Aperture outline, shown above left relief if component preview enabled.
        r=size*.5
        if typ==2:
            pts=[]
            for side,seq in ((1,range(41)),(-1,range(40,-1,-1))):
                for k in seq:
                    a=r*1.8*(2*k/40.-1); x=cx+a; y=cy+r*.65*math.sin(a/max(r,.1)*1.6)+side*r*.3
                    pts.append(rg.Point3d(x,y,gap+x*tilt))
        elif typ==4:
            pts=[rg.Point3d(cx+r*math.cos(k*math.pi/24),cy+r*math.sin(k*math.pi/24),gap+(cx+r*math.cos(k*math.pi/24))*tilt) for k in range(48)]
        else:
            a,b=(r,r) if typ==0 else (r*1.6,r*.32)
            pts=[rg.Point3d(cx+x,cy+y,gap+(cx+x)*tilt) for x,y in ((-a,-b),(a,-b),(a,b),(-a,b))]
        pts.append(pts[0]); paths.append(rg.PolylineCurve(pts))
    
    config=json.dumps(dict(w=w,d=d,nx=nx,ny=ny,initial=initial,speed=speed,travel=travel,size=size,grain=grain,tilt=tilt,slope=slope,centers=centers,gap=gap))
    config=json.dumps(dict(json.loads(config), rotation=float(Rotation_Angle), angular_speed=max(0.1,float(Rotation_Speed)), direction=0.0))
    # Path is the world-XY trajectory of the plate centre.
    import rhinoscriptsyntax as rs
    crv=Movement_Curve
    if crv is not None and not isinstance(crv,rg.Curve):
        try: crv=rs.coercecurve(crv)
        except Exception: crv=None
    if crv is not None and crv.IsValid:
        crv=crv.DuplicateCurve()
        crv.Transform(rg.Transform.PlanarProjection(rg.Plane.WorldXY))
        travel=crv.GetLength()
        if travel<=1e-8: crv=None
    if crv is not None:
        samples=max(2,min(20000,int(math.ceil(travel/max(.25,min(dx,dy)*.25)))+1))
        pts=[crv.PointAtNormalizedLength(k/float(samples-1)) for k in range(samples)]
        path=[(pt.X,pt.Y) for pt in pts]
        bb=crv.GetBoundingBox(True)
        xmin,ymin,xmax,ymax=bb.Min.X,bb.Min.Y,bb.Max.X,bb.Max.Y
    else:
        travel=max(0.,float(Movement_Distance))
        path=[(w*.5-travel*.5,d*.5),(w*.5+travel*.5,d*.5)]
        xmin,ymin=path[0]; xmax,ymax=path[-1]
        print('No movement curve: using straight fallback. Set one curve on Movement_Curve.')
    angle=float(Rotation_Angle)
    rx=math.hypot(w,d)*.5 if abs(angle)>1e-9 else w*.5
    ry=math.hypot(w,d)*.5 if abs(angle)>1e-9 else d*.5
    pad=max(30.,margin,initial/max(slope,.01))
    bx=math.floor((xmin-rx-pad)/dx)*dx
    by=math.floor((ymin-ry-pad)/dy)*dy
    bnx=int(math.ceil((xmax+rx+pad-bx)/dx))
    bny=int(math.ceil((ymax+ry+pad-by)/dy))
    config=json.dumps(dict(json.loads(config),travel=travel,path=path,closed=bool(crv is not None and crv.IsClosed)))
    print('Path length %.1f mm'%travel)
    # Raise plate sufficiently for the expanded receiver; preserve existing clearance rule.
    config=json.dumps(dict(json.loads(config),bx=bx,by=by,bnx=bnx,bny=bny))
    base=[rg.PolylineCurve([rg.Point3d(x,y,0) for x,y in [(bx,by),(bx+bnx*dx,by),(bx+bnx*dx,by+bny*dy),(bx,by+bny*dy),(bx,by)]])]
    print('Receiver: %.1f x %.1f mm (%d x %d cells)'%(bnx*dx,bny*dy,bnx,bny))
    print('Translation and rotation configured.')
    return json.loads(config)

a=plate(Width, Depth, Sand_Amount, Movement_Speed, Movement_Distance, Hole_Count, Hole_Shape, Hole_Size, Grain_Size, Border, Surface_Angle, Repose, Grid, Rotation_Angle, Rotation_Speed, Movement_Curve)
b=plate(Width, Depth, Sand_Amount_B, Movement_Speed_B, Movement_Distance_B, Hole_Count_B, Hole_Shape_B, Hole_Size_B, Grain_Size, Border, Surface_Angle, Repose, Grid, Rotation_Angle_B, Rotation_Speed_B, Movement_Curve_B)
c=plate(Width, Depth, Sand_Amount_C, Movement_Speed_C, Movement_Distance_C, Hole_Count_C, Hole_Shape_C, Hole_Size_C, Grain_Size, Border, Surface_Angle, Repose, Grid, Rotation_Angle_C, Rotation_Speed_C, Movement_Curve_C)
# Independent speed multipliers at start, middle and end of playback.
for cfg, values in ((a,(Speed_Start_A,Speed_Middle_A,Speed_End_A)),(b,(Speed_Start_B,Speed_Middle_B,Speed_End_B)),(c,(Speed_Start_C,Speed_Middle_C,Speed_End_C))):
    cfg['speed_profile']=[max(.1,float(v if v is not None else 1.)) for v in values]
# Separate default paths if the second curve is not referenced.
if Movement_Curve_B is None:
    shift=a['d']+max(30.,float(Border))
    b['path']=[(x,y+shift) for x,y in b['path']]
    b['by']+=shift
if Movement_Curve_C is None:
    shift=2*(a['d']+max(30.,float(Border)))
    c['path']=[(x,y+shift) for x,y in c['path']]
    c['by']+=shift
plates=[a,b,c]
dx=a['w']/a['nx']; dy=a['d']/a['ny']
bx=math.floor(min(p['bx'] for p in plates)/dx)*dx
by=math.floor(min(p['by'] for p in plates)/dy)*dy
bnx=int(math.ceil((max(p['bx']+p['bnx']*dx for p in plates)-bx)/dx))
bny=int(math.ceil((max(p['by']+p['bny']*dy for p in plates)-by)/dy))
gap=max(p['gap'] for p in plates)
for p in plates:
    p['gap']=gap
    gap+=max(30.,p['initial']+abs(p['w']*p['tilt'])+20.)
# Receiver slope in world XY; z=0 at its lowest corner.
angle=math.radians(float(Bottom_Plate_Angle or 0))
direction=math.radians(float(Bottom_Plate_Direction or 0))
sx=math.tan(angle)*math.cos(direction); sy=math.tan(angle)*math.sin(direction)
z0=-min(0.,bnx*dx*sx)-min(0.,bny*dy*sy)
# Keep both sources above the highest receiver corner.
raise_by=z0+max(0.,bnx*dx*sx)+max(0.,bny*dy*sy)
for plate_cfg in plates: plate_cfg['gap']+=raise_by
config=json.dumps(dict(plates=plates,bx=bx,by=by,bnx=bnx,bny=bny,sx=sx,sy=sy,z0=z0))
base=[rg.PolylineCurve([rg.Point3d(x,y,z0+(x-bx)*sx+(y-by)*sy) for x,y in [(bx,by),(bx+bnx*dx,by),(bx+bnx*dx,by+bny*dy),(bx,by+bny*dy),(bx,by)]])]
paths=[]
print('Shared receiver %.1f x %.1f mm'%(bnx*dx,bny*dy))
