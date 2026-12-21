bl_info = {'name':'BranchFlow: Surface Branch Generator','author':'deepakraj','version':(4,22,0),'blender':(4,2,0),'location':'View3D > Sidebar > BranchFlow','category':'Object'}
import bpy, math, random, time
from mathutils import Vector
from collections import Counter, defaultdict
from bisect import bisect_right

def boundary(mesh, matrix):
    counts=Counter(tuple(sorted(e)) for p in mesh.polygons for e in p.edge_keys)
    adj=defaultdict(list)
    for (a,b),n in counts.items():
        if n==1: adj[a].append(b); adj[b].append(a)
    if not adj or any(len(v)!=2 for v in adj.values()):
        raise ValueError('Use an open ribbon mesh with a continuous outer boundary.')
    loops=[]; unseen=set(adj)
    while unseen:
        first=min(unseen); seq=[first]; prev=first; cur=adj[first][0]
        while cur!=first:
            if cur in seq: raise ValueError('Invalid boundary.')
            seq.append(cur); nxt=next(x for x in adj[cur] if x!=prev); prev,cur=cur,nxt
        unseen.difference_update(seq)
        loops.append([matrix@mesh.vertices[i].co for i in seq])
    return max(loops,key=lambda q:sum((q[i]-q[i-1]).length for i in range(len(q))))

def path(q,a,b):
    return [q[i%len(q)] for i in range(a,b+1)]

def lengths(q):
    s=[0.0]
    for a,b in zip(q,q[1:]): s.append(s[-1]+(b-a).length)
    return s

def sample(q,s,t):
    d=t*s[-1]; i=min(len(q)-2,max(0,bisect_right(s,d)-1)); return q[i].lerp(q[i+1],(d-s[i])/max(s[i+1]-s[i],1e-12))

def split(q):
    # Identify four corners using turning angle and evaluate candidate opposite sides.
    n=len(q); scores=[]
    for i,p in enumerate(q):
        a=q[i-1]-p; b=q[(i+1)%n]-p
        if a.length>1e-9 and b.length>1e-9: scores.append((math.pi-a.angle(b),i))
    candidates=[i for _,i in sorted(scores,reverse=True)[:16]]
    from itertools import combinations
    best=None
    for corners in combinations(sorted(candidates),4):
        a,b,c,d=corners
        sides=[path(q,a,b),path(q,b,c),path(q,c,d),path(q,d,a+n)]
        lens=[lengths(x)[-1] for x in sides]
        for k in (0,1):
            x,y=sides[k],list(reversed(sides[k+2])); lx,ly=lens[k],lens[k+2]
            ends=lens[(k+1)%4]+lens[(k+3)%4]
            if min(lx,ly)<=1e-9 or ends<=1e-9: continue
            sx,sy=lengths(x),lengths(y)
            widths=[(sample(x,sx,t)-sample(y,sy,t)).length for t in (0,.25,.5,.75,1)]
            mean=sum(widths)/5
            if mean<1e-9: continue
            score=min(lx,ly)/max(ends,1e-9)*min(lx,ly)/max(lx,ly)/(1+max(widths)/mean-min(widths)/mean)
            if best is None or score>best[0]: best=(score,x,y,sides[(k+1)%4],list(reversed(sides[(k+3)%4])))
    if best is None: raise ValueError('Could not identify opposite ribbon edges.')
    return best[1:]

def cylinder(v,f,a,b,r,n,segments,settings,index):
    axis=b-a
    if axis.length<1e-8:return False
    rot=axis.to_track_quat('Z','Y'); base=len(v)
    natural=settings.obf_natural
    rng=random.Random(settings.obf_seed+index*10007)
    phase=[rng.uniform(0,2*math.pi) for _ in range(6)]
    variation=1+rng.uniform(-settings.obf_irregularity,settings.obf_irregularity)*.35 if natural else 1
    for i in range(segments+1):
        t=i/segments
        p=a.lerp(b,t)
        if natural:
            envelope=math.sin(math.pi*t)
            p+=rot@Vector((math.sin(2*math.pi*t+phase[0])*envelope*max(r,axis.length*.025)*settings.obf_bend,math.sin(math.pi*t+phase[1])*envelope*max(r,axis.length*.025)*settings.obf_bend,0))
        for j in range(n):
            angle=2*math.pi*j/n
            radius=r
            if natural:
                taper=1-settings.obf_taper*t
                uneven=1+settings.obf_irregularity*(.45*math.sin(2*math.pi*t+phase[2])+.25*math.sin(5*math.pi*t+phase[3]))
                bark=1+settings.obf_bark*(.55*math.sin(5*angle+phase[4]+t*2)+.35*math.sin(9*angle+phase[5]-t*3))
                radius=max(r*.08,r*variation*taper*uneven*bark)
            v.append(p+rot@Vector((radius*math.cos(angle),radius*math.sin(angle),0)))
    for i in range(segments):
        low=base+i*n; high=low+n
        for j in range(n):
            k=(j+1)%n; f.append((low+j,low+k,high+k,high+j))
    end=base+segments*n
    f.extend([tuple(base+j for j in reversed(range(n))),tuple(end+j for j in range(n))])
    return True


def segment_count(settings):
    return max(32 if settings.obf_bend>0 else 12,settings.obf_segments) if settings.obf_natural else settings.obf_segments


def signed_branch_gap(r, settings):
    diameter = 2*r
    gap = diameter*.1 if settings.obf_auto_gap else (-diameter*settings.obf_overlap_percent/100 if settings.obf_gap_mode == "OVERLAP" else settings.obf_gap)
    return max(-.9*diameter, gap)


def branch_radius(base,settings):
    return (base if settings.obf_auto_size else settings.obf_diameter/2)*settings.obf_scale


def check_budget(v,settings):
    if len(v)+settings.obf_radial*(segment_count(settings)+1)>1500000:
        raise ValueError('Mesh exceeds 1.5 million vertices. Reduce subdivisions or increase spacing.')

# Preview is a temporary mesh object, updated in place, not a draw overlay.
_cache = {}
_busy = False
_pending = {}


def capture_view(scene, context):
    region = getattr(context.space_data, 'region_3d', None)
    if region is None:
        raise ValueError('Use the BranchFlow panel in a 3D viewport.')
    q = region.view_rotation
    scene.obf_view_right = q @ Vector((1,0,0))
    scene.obf_view_up = q @ Vector((0,1,0))
    scene.obf_view_valid = True


def natural_center(p,tangent,t,r,settings,phase,tree=None,closed=False,path_length=None):
    if not settings.obf_natural or settings.obf_bend<=0:return p
    if not closed and (t<=1e-9 or t>=1-1e-9):return p
    envelope=1.0 if closed else math.sin(math.pi*t)
    amplitude=max(r*1.5,(path_length or 0)*.035)*settings.obf_bend
    wave=math.sin(2*math.pi*t+phase) if closed else (.8+.2*math.sin(2*math.pi*t+phase))*(1 if math.cos(phase)>=0 else -1)
    shift=amplitude*envelope*wave
    if tree is not None and settings.obf_snap_surface:
        hit,normal,_,_=tree.find_nearest(p)
        if hit is None:return p
        lateral=normal.cross(tangent)
        if lateral.length<1e-8:return p
        lateral.normalize()
        # Use actual tangential progress, not the distance from an offset center.
        # Try the opposite side if the intended side is clipped by a boundary.
        best=None; progress=0.0
        for sign in (1,-1):
            for factor in (1.0,.5,.25,.125):
                delta=shift*factor*sign
                near,norm,_,_=tree.find_nearest(hit+lateral*delta)
                if near is None or norm.dot(normal)<=.25:continue
                move=near-hit
                achieved=move.dot(lateral)*(1 if delta>0 else -1)
                if move.length>abs(delta)*1.75+1e-9:continue
                if achieved>progress:
                    best=near+norm*settings.obf_offset; progress=achieved
                if achieved>=abs(shift)*.65:return best
            if progress>=abs(shift)*.25:break
        return best if best is not None else p
    lateral=tangent.to_track_quat('Z','Y')@Vector((1,0,0))
    return p+lateral*shift


def sweep_branch(v,f,q,r,settings,index,surface_tree=None):
    # Preserve every intersection corner, with extra rings for natural bark.
    clean=[q[0]]
    for p in q[1:]:
        if (p-clean[-1]).length>1e-9: clean.append(p)
    q=clean
    if len(q)<2:return False
    ss=lengths(q); total=ss[-1]
    if total<1e-8 or total<settings.obf_min_length:return False
    if not settings.obf_follow and not (surface_tree is not None and settings.obf_snap_surface):
        a,b=q[0],q[-1]; mid=(a+b)*.5
        check_budget(v,settings)
        factor=min(1,settings.obf_length) if settings.obf_clip else settings.obf_length
        return cylinder(v,f,mid+(a-mid)*factor,mid+(b-mid)*factor,r,settings.obf_radial,segment_count(settings),settings,index)
    # Trim/extend by arc length; do not scale the curved path away from the surface.
    half=total*settings.obf_length*.5
    low=total*.5-half; high=total*.5+half
    def at(d):
        if d<0:return q[0]+(q[1]-q[0]).normalized()*d
        if d>total:return q[-1]+(q[-1]-q[-2]).normalized()*(d-total)
        return sample(q,ss,d/total)
    low-=settings.obf_extension; high+=settings.obf_extension
    if settings.obf_clip or (surface_tree is not None and settings.obf_snap_surface):
        low=max(0,low); high=min(total,high)
    if high-low<1e-9:return False
    ds=sorted(set([low,high]+[d for d in ss if low<d<high]+[low+(high-low)*i/segment_count(settings) for i in range(1,segment_count(settings))]))
    ds=[d for i,d in enumerate(ds) if i==0 or d-ds[i-1]>1e-9]
    centers=[at(d) for d in ds]; n=settings.obf_radial
    if settings.obf_conform<1 and not (surface_tree is not None and settings.obf_snap_surface):
        first,last=centers[0],centers[-1]
        centers=[first.lerp(last,(d-low)/(high-low)).lerp(p,settings.obf_conform) for p,d in zip(centers,ds)]
    if surface_tree is not None and settings.obf_snap_surface:
        snapped=[]
        for p in centers:
            hit,normal,_,_=surface_tree.find_nearest(p)
            if hit is None: raise ValueError('Could not project branch onto selected surface.')
            snapped.append(hit+normal*settings.obf_offset)
        keep=[0]
        for i in range(1,len(snapped)):
            if (snapped[i]-snapped[keep[-1]]).length>1e-9:keep.append(i)
        if len(keep)<2:return False
        centers=[snapped[i] for i in keep]; ds=[ds[i] for i in keep]
    if len(v)+len(ds)*n>1500000:raise ValueError('Mesh exceeds 1.5 million vertices; increase gap or reduce subdivisions.')
    base=len(v); rng=random.Random(settings.obf_seed+index*10007)
    phase=[rng.uniform(0,2*math.pi) for _ in range(6)]
    variation=1+rng.uniform(-settings.obf_irregularity,settings.obf_irregularity)*.35
    if settings.obf_natural and settings.obf_bend>0:
        centers=[natural_center(p,(centers[min(len(centers)-1,i+1)]-centers[max(0,i-1)]).normalized(),(d-low)/(high-low),r,settings,phase[0],surface_tree,path_length=high-low) for i,(p,d) in enumerate(zip(centers,ds))]
    last_tangent=None; u=None
    for i,(p,d) in enumerate(zip(centers,ds)):
        a=centers[max(0,i-1)]; b=centers[min(len(centers)-1,i+1)]
        tangent=(b-a).normalized()
        if tangent.length<1e-8:tangent=(centers[min(i+1,len(centers)-1)]-p).normalized() if i<len(centers)-1 else last_tangent
        if u is None:
            u=tangent.to_track_quat('Z','Y')@Vector((1,0,0))
        else:
            u=last_tangent.rotation_difference(tangent)@u
        w=tangent.cross(u).normalized(); u=w.cross(tangent).normalized(); last_tangent=tangent
        t=(d-low)/(high-low)
        for j in range(n):
            angle=2*math.pi*j/n; radius=r
            if settings.obf_natural:
                radius=max(r*.08,r*variation*(1-settings.obf_taper*t)*(1+settings.obf_irregularity*(.45*math.sin(2*math.pi*t+phase[2])+.25*math.sin(5*math.pi*t+phase[3])))*(1+settings.obf_bark*(.55*math.sin(5*angle+phase[4]+t*2)+.35*math.sin(9*angle+phase[5]-t*3))))
            v.append(p+(u*math.cos(angle)+w*math.sin(angle))*radius)
    for i in range(len(ds)-1):
        a=base+i*n; b=a+n
        for j in range(n):
            k=(j+1)%n; f.append((a+j,a+k,b+k,b+j))
    end=base+(len(ds)-1)*n
    f.extend([tuple(base+j for j in reversed(range(n))),tuple(end+j for j in range(n))])
    return True


def trace_sections(adj):
    # Walk every graph edge once, splitting at junctions instead of dropping limbs.
    edges={tuple(sorted((a,b))) for a in adj for b in adj[a] if a!=b}
    def walk(a,b):
        path=[a,b]; edges.discard(tuple(sorted((a,b))))
        while len(adj[b])==2:
            nxt=next((c for c in adj[b] if tuple(sorted((b,c))) in edges),None)
            if nxt is None:break
            edges.remove(tuple(sorted((b,nxt)))); path.append(nxt); b=nxt
        return path
    for a in sorted(adj):
        if len(adj[a])!=2:
            for b in sorted(adj[a]):
                if tuple(sorted((a,b))) in edges:yield walk(a,b)
    while edges:
        a,b=min(edges); yield walk(a,b)

def directed_sections(q, along, eps, max_angle):
    """Split at projected reversals and sharp corners; retain all nonzero runs."""
    if len(q)<2:return
    run=[q[0]]; sign=0; previous=None
    for a,b in zip(q,q[1:]):
        d=b-a
        if d.length<=eps:continue
        delta=d.dot(along)
        current=1 if delta>eps else -1 if delta<-eps else 0
        if current==0:
            if len(run)>1:yield run if sign>=0 else run[::-1]
            run=[b]; sign=0; previous=None
            continue
        sharp=previous is not None and previous.angle(d)>max_angle
        if (sign and current!=sign) or sharp:
            if len(run)>1:yield run if sign>=0 else run[::-1]
            run=[a]
        run.append(b); sign=current; previous=d
    if len(run)>1:yield run if sign>=0 else run[::-1]


def prepare_section(q,along,eps,settings):
    runs=directed_sections(q,along,eps,settings.obf_max_bend) if settings.obf_direction_lock else [q]
    for run in runs:
        if len(run)<2:continue
        if (run[-1]-run[0]).dot(along)<0:run=run[::-1]
        yield run


def view_geometry(obj, context, settings):
    if not settings.obf_view_valid:
        capture_view(settings, context)
    right=Vector(settings.obf_view_right).normalized()
    up=Vector(settings.obf_view_up).normalized()
    angle=settings.obf_angle + (math.pi/2 if settings.obf_orientation=='ALONG' else 0)
    cross=right*math.cos(angle)-up*math.sin(angle)
    along=up*math.cos(angle)+right*math.sin(angle)
    ev=obj.evaluated_get(context.evaluated_depsgraph_get()); mesh=ev.to_mesh()
    try:
        mesh.calc_loop_triangles()
        points=[ev.matrix_world@v.co for v in mesh.vertices]
        triangles=[tuple(t.vertices) for t in mesh.loop_triangles]
    finally:
        ev.to_mesh_clear()
    if not triangles: raise ValueError('Mesh has no faces.')
    origin=points[0]
    xs=[(p-origin).dot(cross) for p in points]
    ys=[(p-origin).dot(along) for p in points]
    lo,hi=min(xs),max(xs); height=max(ys)-min(ys)
    if min(hi-lo,height)<1e-8:
        raise ValueError('Surface is edge-on. Orbit and capture view again.')
    r=branch_radius(height/50,settings)
    gap=signed_branch_gap(r,settings)
    pitch=max(2*r+gap,1e-9); count=max(1,math.ceil((hi-lo)/pitch))
    if count>3000: raise ValueError('Too many stations; increase branch diameter or gap.')
    step=(hi-lo)/count; eps=max((hi-lo)*1e-10,1e-10)
    # Add a station to disconnected projected islands too narrow for the regular grid.
    stations=[lo+(i+.5)*step for i in range(count)]
    if settings.obf_adaptive:
        parent=list(range(len(points)))
        def root(a):
            while parent[a]!=a:
                parent[a]=parent[parent[a]]; a=parent[a]
            return a
        for a,b,c in triangles:
            parent[root(b)]=root(a); parent[root(c)]=root(a)
        ranges={}
        for tri in triangles:
            for j in tri:
                k=root(j); x=xs[j]
                if k not in ranges:ranges[k]=[x,x]
                else:ranges[k]=[min(ranges[k][0],x),max(ranges[k][1],x)]
        for mn,mx in ranges.values():
            if mx-mn>eps and not any(mn+eps<x<mx-eps for x in stations):stations.append((mn+mx)*.5)
        # Cover narrow boundary lobes between neighboring sample stations.
        edge_counts=Counter(tuple(sorted((a,b))) for tri in triangles for a,b in zip(tri,tri[1:]+tri[:1]))
        badj=defaultdict(set)
        for (a,b),n in edge_counts.items():
            if n==1:badj[a].add(b); badj[b].add(a)
        regular=sorted(stations)
        from bisect import bisect_left
        extras=[]
        for j,neighbors in badj.items():
            if len(neighbors)!=2:continue
            x=xs[j]; ns=[xs[k] for k in neighbors]
            if x>max(ns)+eps: a,b=max(ns),x
            elif x<min(ns)-eps: a,b=x,min(ns)
            else:continue
            i=bisect_left(regular,a+eps)
            if i==len(regular) or regular[i]>=b-eps:
                mid=(a+b)*.5
                if not extras or all(abs(mid-z)>step*.25 for z in extras):extras.append(mid)
        stations.extend(extras)
    stations=sorted(set(stations))
    if len(stations)>3000:raise ValueError('Too many slice stations; increase spacing.')
    from bisect import bisect_left
    bins=[[] for _ in stations]
    for tri in triangles:
        mn=min(xs[j] for j in tri); mx=max(xs[j] for j in tri)
        for i in range(bisect_left(stations,mn-eps),bisect_right(stations,mx+eps)):bins[i].append(tri)
    v=[]; f=[]; generated=0
    # Offset toward the captured viewer, not along arbitrary mesh normals.
    surface_tree=BVHTree.FromPolygons(points,triangles,all_triangles=True) if settings.obf_snap_surface else None
    toward=right.cross(up).normalized()*(0 if settings.obf_snap_surface else settings.obf_offset)
    for x,tris in zip(stations,bins):
        nodes={}; adj=defaultdict(set)
        for tri in tris:
            hits=[]
            if all(abs(xs[j]-x)<=eps for j in tri):continue
            for j,k in zip(tri,tri[1:]+tri[:1]):
                dj=xs[j]-x; dk=xs[k]-x
                if abs(dj)<=eps:
                    key=(j,j); nodes[key]=points[j]; hits.append(key)
                if dj*dk<0 and abs(dj)>eps and abs(dk)>eps:
                    key=tuple(sorted((j,k))); nodes[key]=points[j].lerp(points[k],dj/(dj-dk)); hits.append(key)
            hits=list(dict.fromkeys(hits))
            if len(hits)==2:
                a,b=hits
                if (nodes[a]-nodes[b]).length>eps:adj[a].add(b); adj[b].add(a)
        for section in trace_sections(adj):
            q=[nodes[k]+toward for k in section]
            if (q[0]-origin).dot(along)>(q[-1]-origin).dot(along):q.reverse()
            for run in prepare_section(q,along,eps,settings):
                generated+=int(sweep_branch(v,f,run,r,settings,generated,surface_tree=surface_tree))
    if not f: raise ValueError('No branches generated from this view. Try another view or smaller diameter.')
    return v,f,generated


# Annotation guides are persistent, source-local curves, drawn by surface ray casting.
from mathutils.bvhtree import BVHTree
from mathutils.kdtree import KDTree
from bpy_extras import view3d_utils


def guide_objects(obj):
    return [c for c in obj.children if c.type=='CURVE' and c.get('obf_alignment_guide')]


def surface_data(obj, context):
    ev=obj.evaluated_get(context.evaluated_depsgraph_get()); mesh=ev.to_mesh()
    try:
        mesh.calc_loop_triangles()
        pts=[ev.matrix_world@v.co for v in mesh.vertices]
        tris=[tuple(t.vertices) for t in mesh.loop_triangles]
    finally: ev.to_mesh_clear()
    if not tris: raise ValueError('Source mesh has no faces.')
    return pts,tris,BVHTree.FromPolygons(pts,tris,all_triangles=True)


class BRANCH_OT_draw_guide(bpy.types.Operator):
    bl_idname='object.obf_draw_guide'; bl_label='Draw Alignment Guide'; bl_options={'UNDO'}
    def invoke(self,context,event):
        if context.area is None or context.area.type != 'VIEW_3D' or context.mode != 'OBJECT':
            self.report({'ERROR'},'Use the 3D View in Object Mode.'); return {'CANCELLED'}
        self.obj=getattr(context.scene,"obf_source",None) if getattr(context.scene,"obf_live",False) else context.active_object
        if not self.obj or self.obj.type!='MESH':
            self.report({'ERROR'},'Select the source mesh first.'); return {'CANCELLED'}
        try: _,_,self.tree=surface_data(self.obj,context)
        except Exception as e: self.report({'ERROR'},str(e)); return {'CANCELLED'}
        self.area=context.area; self.region=next((r for r in self.area.regions if r.type=='WINDOW'),None)
        self.rv=context.space_data.region_3d
        if self.region is None: return {'CANCELLED'}
        self.points=[]; self.drawing=False; self.handler=bpy.types.SpaceView3D.draw_handler_add(self.draw_overlay,(), 'WINDOW','POST_VIEW')
        context.window_manager.modal_handler_add(self)
        self.area.header_text_set('Draw on mesh: hold left mouse, release to save; Esc cancels.')
        return {'RUNNING_MODAL'}
    def draw_overlay(self):
        if len(self.points)<2:return
        import gpu
        from gpu_extras.batch import batch_for_shader
        shader=gpu.shader.from_builtin('UNIFORM_COLOR')
        gpu.state.depth_test_set('NONE'); gpu.state.line_width_set(3)
        try:
            shader.bind(); shader.uniform_float('color',(0.1,1.0,0.25,1)); batch_for_shader(shader,'LINE_STRIP',{'pos':self.points}).draw(shader)
        finally: gpu.state.line_width_set(1); gpu.state.depth_test_set('NONE')
    def finish(self):
        bpy.types.SpaceView3D.draw_handler_remove(self.handler,'WINDOW'); self.area.header_text_set(None); self.area.tag_redraw()
    def hit(self,event):
        xy=(event.mouse_x-self.region.x,event.mouse_y-self.region.y)
        if not (0<=xy[0]<self.region.width and 0<=xy[1]<self.region.height):return
        a=view3d_utils.region_2d_to_origin_3d(self.region,self.rv,xy)
        d=view3d_utils.region_2d_to_vector_3d(self.region,self.rv,xy)
        p,_,_,_=self.tree.ray_cast(a,d)
        if p is not None and (not self.points or (p-self.points[-1]).length>1e-7):self.points.append(p)
        self.area.tag_redraw()
    def modal(self,context,event):
        if event.type in {'ESC','RIGHTMOUSE'}:
            self.finish(); return {'CANCELLED'}
        if event.type=='LEFTMOUSE' and event.value=='PRESS':
            self.drawing=True; self.hit(event); return {'RUNNING_MODAL'}
        if event.type=='MOUSEMOVE' and self.drawing:
            self.hit(event); return {'RUNNING_MODAL'}
        if event.type=='LEFTMOUSE' and event.value=='RELEASE' and self.drawing:
            self.hit(event); self.finish()
            if len(self.points)<2:
                self.report({'WARNING'},'Draw a longer stroke on the mesh.'); return {'CANCELLED'}
            cu=bpy.data.curves.new('Branch Alignment Guide','CURVE'); cu.dimensions='3D'; cu.bevel_depth=max(max(self.obj.dimensions)*.0007,1e-6); cu.bevel_resolution=0
            sp=cu.splines.new('POLY'); sp.points.add(len(self.points)-1)
            inv=self.obj.matrix_world.inverted_safe()
            for p,q in zip(sp.points,self.points):p.co=(* (inv@q),1)
            out=bpy.data.objects.new('Alignment Guide',cu); context.collection.objects.link(out); out.parent=self.obj
            out['obf_alignment_guide']=True; out.hide_render=True; out.hide_select=True; out.show_in_front=True; out.color=(.1,1,.25,1)
            if context.scene.obf_guide_mode: changed(context.scene,context)
            else: context.scene.obf_guide_mode=True
            return {'FINISHED'}
        if not self.drawing:return {'PASS_THROUGH'}
        return {'RUNNING_MODAL'}


class BRANCH_OT_clear_guides(bpy.types.Operator):
    bl_idname='object.obf_clear_guides'; bl_label='Clear Alignment Guides'; bl_options={'REGISTER','UNDO'}
    def execute(self,context):
        s=context.scene; obj=getattr(s,"obf_source",None) if getattr(s,"obf_live",False) else context.active_object
        if obj:
            for g in guide_objects(obj):
                data=g.data; bpy.data.objects.remove(g,do_unlink=True)
                if not data.users:bpy.data.curves.remove(data)
        s.obf_guide_mode=False
        return {'FINISHED'}


def annotation_geometry(obj,context,s):
    pts,tris,tree=surface_data(obj,context)
    extent=max(max(p[i] for p in pts)-min(p[i] for p in pts) for i in range(3))
    if extent<1e-9:raise ValueError('Mesh is too small.')
    r=branch_radius(extent/100,s); gap=signed_branch_gap(r,s)
    pitch=max(2*r+gap,extent/3000); step=pitch*.22
    samples=[]; tangents=[]; seeds=[]
    for g in guide_objects(obj):
        for sp in g.data.splines:
            q=[g.matrix_world@Vector(p.co[:3]) for p in sp.points]
            if len(q)<2:continue
            for _ in range(s.obf_guide_smooth):
                q=[q[0]]+[(a+b*2+c)*.25 for a,b,c in zip(q,q[1:],q[2:])]+[q[-1]]
            for a,b in zip(q,q[1:]):
                if (b-a).length<1e-9:continue
                n=max(1,min(500,math.ceil((b-a).length/step)))
                for j in range(n):
                    p,normal,_,_=tree.find_nearest(a.lerp(b,j/n))
                    if p is None:continue
                    samples.append(p); tangents.append((b-a).normalized()); seeds.append(p)
    if not samples:raise ValueError('Draw at least one alignment guide on the selected mesh.')
    kd=KDTree(len(samples))
    for i,p in enumerate(samples):kd.insert(p,i)
    kd.balance()
    def direction(p,n,previous):
        nearest=kd.find_n(p,min(12,len(samples)))
        ref=previous if previous is not None else tangents[nearest[0][1]]
        d=Vector((0,0,0))
        for _,i,dist in nearest:
            t=tangents[i]; t=t-n*t.dot(n)
            if t.length<1e-8:continue
            t.normalize()
            if t.dot(ref)<0:t=-t
            d+=t/(dist+pitch*.5)**2
        if d.length<1e-10:return None
        d.normalize()
        if s.obf_guide_strength<1:
            base=Vector(s.obf_view_right if s.obf_orientation=='ALONG' else s.obf_view_up)
            base=base-n*base.dot(n)
            if base.length>1e-8:
                base.normalize()
                if base.dot(d)<0:base=-base
                d=base.lerp(d,s.obf_guide_strength).normalized()
        if s.obf_guide_reverse and previous is None:d=-d
        return d
    # Spatial occupancy: sample accepted paths densely, not just their endpoints.
    cells=defaultdict(list)
    def key(p):return tuple(math.floor(c/pitch) for c in p)
    def close(p,n,threshold):
        x,y,z=key(p)
        for i in range(x-1,x+2):
            for j in range(y-1,y+2):
                for k in range(z-1,z+2):
                    for a,b in cells.get((i,j,k),()):
                        if n.dot(b)>.15 and (p-a).length<threshold:return True
        return False
    def trace(start,normal,initial):
        q=[]; p=start; n=normal; d=initial
        for _ in range(min(12000,math.ceil(extent/step)*12)):
            t=direction(p,n,d)
            if t is None:break
            target=p+t*step
            a=b=None
            for fraction in (1,.5,.25):
                a,b,_,dist=tree.find_nearest(p+t*step*fraction,step*fraction*.95)
                if a is not None and b.dot(n)>0 and (a-p).dot(t)>step*fraction*.12:break
                a=None
            if a is None:break
            delta=a-p
            if delta.length<step*.08 or delta.dot(t)<step*.08:break
            if b.dot(n)<-.2 or close(a,b,pitch*.40):break
            if len(q)>8 and (a-start).length<step*.7:break
            if len(q)>12 and any((a-old[0]).length<step*.45 for old in q[:-8: max(1,len(q)//300)]):break
            q.append((a,b)); p,n,d=a,b,delta.normalized()
        return q
    # Seed on guide strokes first, then a surface-area grid independent of viewport.
    # Bound the sampling budget to keep interactive preview usable.
    area=sum((pts[b]-pts[a]).cross(pts[c]-pts[a]).length*.5 for a,b,c in tris)
    seed_step=max(pitch*(.65 if s.obf_adaptive else 1.0),math.sqrt(area/90000))
    guide_seeds=seeds; seeds=[]
    edge_counts=Counter(tuple(sorted((a,b))) for tri in tris for a,b in zip(tri,tri[1:]+tri[:1]))
    for (a,b),count in edge_counts.items():
        if count!=1:continue
        n=max(1,min(3000,math.ceil((pts[b]-pts[a]).length/seed_step)))
        for j in range(n):seeds.append(pts[a].lerp(pts[b],(j+.5)/n))
    seeds.extend(guide_seeds)
    seeds.extend((pts[a]+pts[b]+pts[c])/3 for a,b,c in tris)
    for a,b,c in tris:
        A,B,C=pts[a],pts[b],pts[c]
        n=max(1,min(400,math.ceil(max((B-A).length,(C-A).length,(C-B).length)/seed_step)))
        for i in range(n):
            for j in range(n-i):
                if len(seeds)>=150000:break
                u=(i+1/3)/n; w=(j+1/3)/n; seeds.append(A+(B-A)*u+(C-A)*w)
            if len(seeds)>=150000:break
        if len(seeds)>=150000:break
    v=[]; f=[]; generated=0
    for seed in seeds:
        p,n,_,_=tree.find_nearest(seed)
        if p is None or close(p,n,pitch*.85):continue
        d=direction(p,n,None)
        if d is None:continue
        left=trace(p,n,-d); right=trace(p,n,d)
        path=left[::-1]+[(p,n)]+right
        if len(path)<2:continue
        q=[a if s.obf_snap_surface else a+b*s.obf_offset for a,b in path]
        if lengths(q)[-1]<max(s.obf_min_length,step*.5):continue
        if sweep_branch(v,f,q,r,s,generated,surface_tree=tree):
            generated+=1
            for a,b in path:cells[key(a)].append((a,b))
    if not f:raise ValueError('No guided branches generated. Try more guides or smaller diameter.')
    return v,f,generated


class BRANCH_OT_view(bpy.types.Operator):
    bl_idname='object.obf_capture_view'; bl_label='Use Current View'; bl_options={'REGISTER','UNDO'}
    def execute(self,context):
        try:
            capture_view(context.scene,context)
            refresh(context.scene,context,False)
            return {'FINISHED'}
        except Exception as e:
            self.report({'ERROR'},str(e)); return {'CANCELLED'}

def ring_sections(points, triangles, values, level, masks=()):
    """Piecewise-linear mesh contours, clipped by optional scalar fields."""
    nodes={}; adj=defaultdict(set)
    eps=max(1e-10, max(abs(x-level) for x in values)*1e-10)
    for tri in triangles:
        if all(abs(values[j]-level)<=eps for j in tri):continue
        hits={}
        for j,k in zip(tri,tri[1:]+tri[:1]):
            a,b=values[j]-level,values[k]-level
            if abs(a)<=eps:hits[(j,j)]=(points[j],tuple(m[j] for m in masks))
            if a*b<0 and abs(a)>eps and abs(b)>eps:
                t=a/(a-b); hits[tuple(sorted((j,k)))]=(points[j].lerp(points[k],t),tuple(m[j]*(1-t)+m[k]*t for m in masks))
        if len(hits)!=2:continue
        (ka,(a,ma)),(kb,(b,mb))=list(hits.items()); low,high=0.,1.
        for u,w in zip(ma,mb):
            if u<0 and w<0:low,high=1.,0.;break
            if u<0:low=max(low,u/(u-w))
            elif w<0:high=min(high,u/(u-w))
        if high-low<=1e-10:continue
        # Clipped endpoints are unique to their original segment.
        if low>1e-10:ka=('clip',)+tuple(sorted((ka,kb)))+(0,)
        if high<1-1e-10:kb=('clip',)+tuple(sorted((list(hits)[0],list(hits)[1])))+(1,)
        # Uniform key types allow the existing deterministic graph walker to sort.
        ka=repr(ka); kb=repr(kb)
        A=a.lerp(b,low); B=a.lerp(b,high)
        if (A-B).length<=eps:continue
        nodes[ka]=A; nodes[kb]=B; adj[ka].add(kb); adj[kb].add(ka)
    for section in trace_sections(adj):yield [nodes[k] for k in section]


def ring_levels(lo,hi,pitch):
    count=max(1,math.ceil((hi-lo)/pitch))
    if count>3000:raise ValueError('Too many ring stations; increase diameter or gap.')
    return [lo+(i+.5)*(hi-lo)/count for i in range(count)]


def ring_tube(v,f,q,r,s,index,tree,axis):
    closed=len(q)>3 and (q[0]-q[-1]).length<1e-7
    if not closed or s.obf_length<.999999:
        return sweep_branch(v,f,q,r,s,index,surface_tree=tree)
    # A periodic tube has no duplicate end caps or taper discontinuity.
    ss=lengths(q); total=ss[-1]
    if total<max(1e-8,s.obf_min_length):return False
    ds=sorted(set(ss[:-1]+[total*i/max(12,segment_count(s)) for i in range(max(12,segment_count(s)))]))
    ds=[d for i,d in enumerate(ds) if i==0 or d-ds[i-1]>1e-9]
    centers=[sample(q,ss,d/total) for d in ds]; n=s.obf_radial
    if len(v)+len(ds)*n>1500000:raise ValueError('Mesh exceeds 1.5 million vertices; increase spacing or reduce subdivision.')
    base=len(v); rng=random.Random(s.obf_seed+index*10007); phase=rng.uniform(0,2*math.pi)
    if s.obf_natural and s.obf_bend>0:
        centers=[natural_center(p,(centers[(i+1)%len(ds)]-centers[i-1]).normalized(),d/total,r,s,phase,tree,True,path_length=total) for i,(p,d) in enumerate(zip(centers,ds))]
    for i,(p,d) in enumerate(zip(centers,ds)):
        tangent=(centers[(i+1)%len(ds)]-centers[i-1]).normalized()
        hit,normal,_,_=tree.find_nearest(p)
        if hit is not None and s.obf_snap_surface:p=hit+normal*s.obf_offset
        u=axis-tangent*axis.dot(tangent)
        if u.length<1e-8:u=tangent.to_track_quat('Z','Y')@Vector((1,0,0))
        u.normalize(); w=tangent.cross(u).normalized(); t=d/total
        for j in range(n):
            a=2*math.pi*j/n; radius=r
            if s.obf_natural:
                radius*=max(.08,(1-s.obf_taper*.5*(1-math.cos(2*math.pi*t)))*(1+s.obf_irregularity*.5*math.sin(6*math.pi*t+phase))*(1+s.obf_bark*.7*math.sin(5*a+2*math.pi*t+phase)))
            v.append(p+(u*math.cos(a)+w*math.sin(a))*radius)
    for i in range(len(ds)):
        a=base+i*n; b=base+((i+1)%len(ds))*n
        for j in range(n):
            k=(j+1)%n; f.append((a+j,a+k,b+k,b+j))
    return True


def annular_field(points, triangles, rho):
    """Intrinsic cross-band coordinate, including nearly vertical portions."""
    import heapq
    edges=Counter(tuple(sorted((a,b))) for tri in triangles for a,b in zip(tri,tri[1:]+tri[:1]))
    boundary_adj=defaultdict(set); graph=defaultdict(list)
    for (a,b),count in edges.items():
        d=(points[a]-points[b]).length
        graph[a].append((b,d)); graph[b].append((a,d))
        if count==1: boundary_adj[a].add(b); boundary_adj[b].add(a)
    if not boundary_adj or any(len(n)!=2 for n in boundary_adj.values()):return None
    unseen=set(boundary_adj); loops=[]
    while unseen:
        stack=[unseen.pop()]; loop=[]
        while stack:
            a=stack.pop(); loop.append(a)
            for b in boundary_adj[a]:
                if b in unseen: unseen.remove(b); stack.append(b)
        loops.append(loop)
    if len(loops)!=2:return None
    loops.sort(key=lambda q:sum(rho[i] for i in q)/len(q))
    def distances(seeds):
        d=[float('inf')]*len(points); queue=[]
        for i in seeds:d[i]=0.; queue.append((0.,i))
        heapq.heapify(queue)
        while queue:
            x,a=heapq.heappop(queue)
            if x!=d[a]:continue
            for b,w in graph[a]:
                y=x+w
                if y<d[b]:d[b]=y; heapq.heappush(queue,(y,b))
        return d
    a,b=map(distances,loops)
    totals=[x+y for x,y in zip(a,b) if math.isfinite(x+y) and x+y>1e-9]
    if not totals or any(not math.isfinite(x+y) or x+y<=1e-9 for x,y in zip(a,b)):return None
    width=sorted(totals)[len(totals)//2]
    return [width*x/(x+y) for x,y in zip(a,b)]


def ring_geometry(obj,context,s):
    pts,tris,tree=surface_data(obj,context)
    # Object local axes determine the ring plane, independent of viewport orbit.
    axes=[obj.matrix_world.to_3x3().col[i].normalized() for i in range(3)]
    idx={'X':0,'Y':1,'Z':2}[s.obf_ring_axis]; axis=axes[idx]; u=axes[(idx+1)%3]; w=axis.cross(u).normalized(); u=w.cross(axis).normalized()
    px=[p.dot(u) for p in pts]; py=[p.dot(w) for p in pts]; pz=[p.dot(axis) for p in pts]
    cx=(min(px)+max(px))*.5; cy=(min(py)+max(py))*.5; cz=(min(pz)+max(pz))*.5
    X=[x-cx for x in px]; Y=[y-cy for y in py]; Z=[z-cz for z in pz]
    ax=max(abs(x) for x in X); ay=max(abs(y) for y in Y)
    if min(ax,ay)<1e-9:raise ValueError('Ring plane is edge-on; change Ring Axis.')
    scale=math.sqrt(ax*ay)
    if not s.obf_ring_ellipse:ax=ay=scale
    rho=[scale*math.hypot(x/ax,y/ay) for x,y in zip(X,Y)]
    band=annular_field(pts,tris,rho) if s.obf_ring_intrinsic else None
    field=band if band is not None else rho
    lo,hi=min(field),max(field)
    if hi-lo<1e-8:raise ValueError('Ring has insufficient radial width.')
    r=branch_radius((hi-lo)/50,s); gap=signed_branch_gap(r,s); pitch=max(2*r+gap,(hi-lo)/3000)
    split=lo+(hi-lo)*s.obf_ring_inner
    # Optional half selection avoids generating on the hidden back of a solid torus.
    masks=() if s.obf_ring_side=='ALL' else ([z if s.obf_ring_side=='POS' else -z for z in Z],)
    v=[]; f=[]; generated=0
    def add(q):
        nonlocal generated
        if s.obf_guide_reverse:q=q[::-1]
        if not s.obf_snap_surface and s.obf_offset:
            q=[p+tree.find_nearest(p)[1]*s.obf_offset for p in q]
        generated+=int(ring_tube(v,f,q,r,s,generated,tree,axis))
    if s.obf_ring_pattern in {'MIX','LOOPS'}:
        lower=split if s.obf_ring_pattern=='MIX' else lo
        if hi-lower>1e-9:
            levels=ring_levels(lower,hi,pitch)
            from bisect import bisect_left
            bins=[[] for _ in levels]
            eps=max(1e-10,(hi-lo)*1e-10)
            for tri in tris:
                mn=min(field[j] for j in tri); mx=max(field[j] for j in tri)
                for k in range(bisect_left(levels,mn-eps),bisect_right(levels,mx+eps)):
                    bins[k].append(tri)
            for level,subset in zip(levels,bins):
                for q in ring_sections(pts,subset,field,level,masks):add(q)
    if s.obf_ring_pattern in {'MIX','RADIAL'}:
        upper=split if s.obf_ring_pattern=='MIX' else hi
        if upper-lo>1e-9:
            count=max(3,math.ceil(2*math.pi*max(ax,ay)/pitch))
            if count>3000:raise ValueError('Too many radial branches; increase diameter or gap.')
            radial_mask=[upper-x for x in field]
            inner_tris=[tri for tri in tris if any(radial_mask[j]>=0 for j in tri)]
            for i in range(count):
                a=2*math.pi*(i+.5)/count; c=math.cos(a); d=math.sin(a)
                values=[-d*x/ax+c*y/ay for x,y in zip(X,Y)]
                half=[c*x/ax+d*y/ay for x,y in zip(X,Y)]
                for q in ring_sections(pts,inner_tris,values,0.,masks+((radial_mask,) if s.obf_ring_pattern=='MIX' else ())+(half,)):add(q)
    if not f:raise ValueError('No ring branches generated. Check ring axis and side.')
    return v,f,generated


def geometry(obj, context, settings, cached=False):
    if settings.obf_ring_pattern!='OFF': return ring_geometry(obj,context,settings)
    if settings.obf_guide_mode: return annotation_geometry(obj,context,settings)
    if settings.obf_view_mode or settings.obf_follow or settings.obf_snap_surface: return view_geometry(obj,context,settings)
    key = (obj.as_pointer(), tuple(tuple(row) for row in obj.matrix_world))
    if cached and key in _cache:
        edges = _cache[key]
    else:
        ev = obj.evaluated_get(context.evaluated_depsgraph_get()); mesh = ev.to_mesh()
        try: edges = split(boundary(mesh, ev.matrix_world))
        finally: ev.to_mesh_clear()
        _cache.clear(); _cache[key] = edges
    a,b,c,d = edges
    if settings.obf_orientation == 'ALONG': a,b=c,d
    sa,sb=lengths(a),lengths(b)
    width=sum((sample(a,sa,t)-sample(b,sb,t)).length for t in (.1,.3,.5,.7,.9))/5
    base=width/50; r=branch_radius(base,settings)
    gap=signed_branch_gap(r,settings)
    shift=max(-.95,min(.95,math.tan(settings.obf_angle)*width/max((sa[-1]+sb[-1])/2,1e-9)))
    # Gap is nominal along the shorter boundary, before chord convergence.
    span=min(sa[-1],sb[-1])*(1-abs(shift))
    count=max(1,min(3000,int((span+gap)/max(2*r+gap,1e-9))))
    v=[]; f=[]; generated=0
    for i in range(count):
        t=(i+.5)/count; u=t*(1-abs(shift))+max(0,-shift); w=u+shift
        start,end=sample(a,sa,u),sample(b,sb,w); mid=(start+end)*.5
        check_budget(v,settings)
        generated+=int(cylinder(v,f,mid+(start-mid)*settings.obf_length,mid+(end-mid)*settings.obf_length,r,settings.obf_radial,segment_count(settings),settings,generated))
    if not f: raise ValueError('No nonzero branches generated.')
    return v,f,generated

def make_mesh(name,v,f):
    m=bpy.data.meshes.new(name); m.from_pydata(v,[],f); m.update()
    mat=bpy.data.materials.get('Branch Wood') or bpy.data.materials.new('Branch Wood')
    mat.diffuse_color=(.28,.12,.045,1); m.materials.append(mat)
    for p in m.polygons: p.use_smooth=len(p.vertices)==4
    return m

def clear_preview(scene):
    cancel_pending(scene)
    out=scene.obf_preview_object; scene.obf_preview_object=None; scene.obf_source=None
    if out and out.get('obf_temporary'):
        m=out.data; bpy.data.objects.remove(out,do_unlink=True)
        if m.users==0: bpy.data.meshes.remove(m)
    _cache.clear()

class PreviewSettings:
    def __init__(self, scene):
        object.__setattr__(self,"scene",scene)
    def __setattr__(self,name,value):
        setattr(self.scene,name,value)
    def __getattr__(self, name):
        if name=='obf_radial': return min(16 if self.scene.obf_natural else 6,self.scene.obf_radial)
        if name=='obf_segments':
            if self.scene.obf_natural and self.scene.obf_bend>0: return 32
            return min(12 if self.scene.obf_natural else 4,self.scene.obf_segments)
        return getattr(self.scene,name)


def refresh(scene,context,cached=True):
    global _busy
    if _busy or not scene.obf_live: return
    cancel_pending(scene)
    _busy=True
    try:
        obj=scene.obf_source
        if not obj or obj.type!='MESH': raise ValueError('Select a source mesh and start preview.')
        settings=PreviewSettings(scene) if scene.obf_fast_preview else scene
        v,f,n=geometry(obj,context,settings,cached)
        m=make_mesh(obj.name+'_PreviewMesh',v,f)
        out=scene.obf_preview_object
        if out and out.get('obf_temporary'):
            old=out.data; out.data=m
            if old.users==0: bpy.data.meshes.remove(old)
        else:
            out=bpy.data.objects.new(obj.name+'_BranchPreview',m); (obj.users_collection[0] if obj.users_collection else scene.collection).objects.link(out)
            out['obf_temporary']=True; out.hide_render=True; out.hide_select=True; out.show_in_front=False
            scene.obf_preview_object=out
        scene.obf_status=f'{n} branches | Bend {settings.obf_bend:.2f} | '+('Fast' if scene.obf_fast_preview else 'Full')
    except Exception as e: scene.obf_status="Preview failed (old preview may remain): "+str(e)
    finally:
        _busy=False
        for window in context.window_manager.windows:
            if window.scene==scene:
                for area in window.screen.areas:
                    if area.type=='VIEW_3D': area.tag_redraw()

def cancel_pending(scene):
    _pending.pop(scene.as_pointer(), None)


def preview_timer():
    if _busy:
        return .1
    now=time.monotonic()
    for key,(deadline,window_id) in list(_pending.items()):
        if deadline>now: continue
        scene=next((s for s in bpy.data.scenes if s.as_pointer()==key),None)
        if scene is None or not scene.obf_live or not scene.obf_auto_refresh:
            _pending.pop(key,None); continue
        windows=list(bpy.context.window_manager.windows)
        window=next((w for w in windows if w.as_pointer()==window_id and w.scene==scene),None)
        if window is None: window=next((w for w in windows if w.scene==scene),None)
        if window is None:
            _pending[key]=(now+.5,window_id)
            scene.obf_status='Preview paused: return to source scene.'
            continue
        area=next((a for a in window.screen.areas if a.type=='VIEW_3D'),None)
        if area is None:
            _pending[key]=(now+.5,window_id)
            scene.obf_status='Preview paused: open a 3D viewport.'
            continue
        region=next((r for r in area.regions if r.type=='WINDOW'),None)
        _pending.pop(key,None)
        try:
            with bpy.context.temp_override(window=window,area=area,region=region):
                refresh(scene,bpy.context,False)
            area.tag_redraw()
        except Exception as exc:
            scene.obf_status='Preview error: '+str(exc)
    if _pending:
        return max(.02,min(.5,min(d for d,w in _pending.values())-time.monotonic()))
    return None


def changed(scene,context):
    if _busy or not getattr(scene,'obf_live',False): return
    if not scene.obf_auto_refresh:
        cancel_pending(scene)
        scene.obf_status='Settings changed - click Start / Refresh Preview'
        return
    window=getattr(context,'window',None)
    _pending[scene.as_pointer()]=(time.monotonic()+scene.obf_preview_delay,window.as_pointer() if window else None)
    scene.obf_status='Preview update queued...'
    if not bpy.app.timers.is_registered(preview_timer):
        bpy.app.timers.register(preview_timer,first_interval=.05)


class BRANCH_OT_preview(bpy.types.Operator):
    bl_idname='object.obf_preview'; bl_label='Start / Refresh Preview'; bl_options={'REGISTER','UNDO'}
    def execute(self,context):
        scene=context.scene; obj=scene.obf_source if scene.obf_live and scene.obf_source else context.active_object
        if not obj or obj.type!='MESH' or obj.get('obf_temporary'):
            self.report({'ERROR'},'Select your curved mesh.'); return {'CANCELLED'}
        if scene.obf_source != obj: clear_preview(scene)
        scene.obf_source=obj; scene.obf_live=True
        for guide in guide_objects(obj): guide.hide_set(False)
        if scene.obf_view_mode or scene.obf_follow: capture_view(scene,context)
        refresh(scene,context,False)
        if scene.obf_status.startswith("Preview failed"):
            self.report({"ERROR"},scene.obf_status); return {"CANCELLED"}
        return {'FINISHED'}

class BRANCH_OT_cancel(bpy.types.Operator):
    bl_idname='object.obf_cancel'; bl_label='Cancel Preview'; bl_options={'REGISTER','UNDO'}
    def execute(self,context):
        scene=context.scene; scene.obf_live=False; clear_preview(scene); scene.obf_status=''; return {'FINISHED'}

class BRANCH_OT_fill(bpy.types.Operator):
    bl_idname='object.one_click_branches'; bl_label='Generate / Apply Branches'; bl_options={'REGISTER','UNDO'}
    @classmethod
    def poll(cls,context): return context.mode=='OBJECT' and (context.scene.obf_source is not None or (context.active_object is not None and context.active_object.type=='MESH'))
    def execute(self,context):
        scene=context.scene; obj=scene.obf_source if scene.obf_live else context.active_object
        try:
            if (scene.obf_view_mode or scene.obf_follow) and not scene.obf_live: capture_view(scene,context)
            v,f,n=geometry(obj,context,scene,False)
            m=make_mesh(obj.name+'_BranchMesh',v,f)
            out=bpy.data.objects.new(obj.name+'_Branches',m); context.collection.objects.link(out)
            scene.obf_live=False; clear_preview(scene); scene.obf_status=f'Generated {n} branches'
            obj.select_set(False); out.select_set(True); context.view_layer.objects.active=out
            if scene.obf_hide: obj.hide_set(True)
            for guide in guide_objects(obj): guide.hide_set(True)
            self.report({'INFO'},scene.obf_status); return {'FINISHED'}
        except Exception as e: self.report({'ERROR'},str(e)); return {'CANCELLED'}

class BRANCH_PT_fill(bpy.types.Panel):
    bl_label='BranchFlow'; bl_idname='BRANCH_PT_one_click'; bl_space_type='VIEW_3D'; bl_region_type='UI'; bl_category='BranchFlow'
    def draw(self,context):
        layout=self.layout; scene=context.scene
        layout.label(text='BranchFlow - Gap / Overlap')
        spacing=layout.box(); spacing.label(text='Branch Spacing / Overlap')
        spacing.prop(scene,'obf_auto_gap')
        spacing.prop(scene,'obf_gap_mode',expand=True)
        row=spacing.row(); row.enabled=not scene.obf_auto_gap and scene.obf_gap_mode=='OVERLAP'; row.prop(scene,'obf_overlap_percent',slider=True)
        row=spacing.row(); row.enabled=not scene.obf_auto_gap and scene.obf_gap_mode=='GAP'; row.prop(scene,'obf_gap',text='Signed Gap (BU)')
        if scene.obf_auto_gap: spacing.label(text='Disable Automatic Gap to edit spacing')
        layout.label(text='Select a curved mesh surface.')
        layout.label(text='Surface-conforming mesh slicing')
        for prop in ('obf_follow','obf_direction_lock','obf_max_bend','obf_clip','obf_conform','obf_adaptive','obf_offset','obf_min_length','obf_extension'): layout.prop(scene,prop)
        ring=layout.box(); ring.label(text='Ring / Mixed Branch Pattern')
        ring.prop(scene,'obf_ring_pattern')
        if scene.obf_ring_pattern!='OFF':
            ring.prop(scene,'obf_ring_intrinsic'); ring.prop(scene,'obf_ring_axis'); ring.prop(scene,'obf_ring_ellipse'); ring.prop(scene,'obf_ring_side')
            if scene.obf_ring_pattern=='MIX': ring.prop(scene,'obf_ring_inner')
            ring.label(text='Ring mode overrides view and guide alignment.')
        box=layout.box(); box.label(text='Annotation Alignment')
        box.prop(scene,'obf_guide_mode')
        box.prop(scene,'obf_snap_surface')
        if scene.obf_snap_surface: box.label(text='Zero offset = centerline on mesh')
        box.operator('object.obf_draw_guide',icon='CURVE_DATA')
        box.operator('object.obf_clear_guides',icon='X')
        if scene.obf_guide_mode:
            box.prop(scene,'obf_guide_strength'); box.prop(scene,'obf_guide_smooth'); box.prop(scene,'obf_guide_reverse')
            box.label(text='Draw multiple strokes around curved areas.')
        layout.prop(scene,'obf_view_mode')
        if scene.obf_view_mode or scene.obf_follow:
            layout.operator('object.obf_capture_view',icon='VIEW_CAMERA')
            layout.label(text='Across = screen vertical; Along = horizontal')
        layout.label(text='Branch Size & Subdivision')
        layout.prop(scene,'obf_auto_size')
        row=layout.row(); row.enabled=not scene.obf_auto_size; row.prop(scene,'obf_diameter')
        layout.prop(scene,'obf_radial')
        layout.prop(scene,'obf_segments')
        box=layout.box(); box.label(text='Natural Branch Shape')
        box.prop(scene,'obf_natural')
        if scene.obf_natural:
            for prop in ('obf_taper','obf_irregularity','obf_bark','obf_bend','obf_seed'): box.prop(scene,prop)
            box.label(text='Natural shape also visible in fast preview')
            box.operator('object.obf_preview',text='Rebuild Bend Preview',icon='FILE_REFRESH')
            if scene.obf_snap_surface or scene.obf_direction_lock:
                box.label(text='Natural bend follows surface when locked')
            if scene.obf_guide_mode and scene.obf_snap_surface:
                box.label(text='Guided bend stays on selected surface')
        for prop in ('obf_scale','obf_length','obf_orientation','obf_angle'): layout.prop(scene,prop)
        layout.prop(scene,'obf_hide')
        layout.prop(scene,'obf_fast_preview')
        layout.prop(scene,'obf_auto_refresh')
        if scene.obf_auto_refresh: layout.prop(scene,'obf_preview_delay')
        layout.operator('object.obf_preview',icon='HIDE_OFF')
        if scene.obf_live: layout.operator('object.obf_cancel',icon='X')
        if scene.obf_status: layout.label(text=scene.obf_status)
        layout.operator('object.one_click_branches',icon='MOD_ARRAY')

classes=(BRANCH_OT_draw_guide,BRANCH_OT_clear_guides,BRANCH_OT_view,BRANCH_OT_preview,BRANCH_OT_cancel,BRANCH_OT_fill,BRANCH_PT_fill)
props=('obf_ring_intrinsic','obf_preview_delay','obf_fast_preview','obf_auto_refresh','obf_ring_pattern','obf_ring_axis','obf_ring_ellipse','obf_ring_side','obf_ring_inner','obf_snap_surface','obf_guide_strength','obf_guide_mode','obf_guide_smooth','obf_guide_reverse','obf_direction_lock','obf_max_bend','obf_clip','obf_conform','obf_follow','obf_adaptive','obf_offset','obf_min_length','obf_extension','obf_natural','obf_taper','obf_irregularity','obf_bark','obf_bend','obf_seed','obf_view_mode','obf_view_valid','obf_view_right','obf_view_up','obf_auto_size','obf_diameter','obf_radial','obf_segments','obf_scale','obf_length','obf_orientation','obf_angle','obf_auto_gap','obf_gap','obf_gap_mode','obf_overlap_percent','obf_hide','obf_live','obf_source','obf_preview_object','obf_status')
def register():
    S=bpy.types.Scene; P=bpy.props
    S.obf_fast_preview=P.BoolProperty(name='Fast Preview',description='Reduced subdivisions for preview; natural shape remains enabled; Apply uses full detail',default=True,update=changed)
    S.obf_auto_refresh=P.BoolProperty(name='Auto Refresh Preview',description='Refresh after you stop adjusting settings',default=True,update=changed)
    S.obf_preview_delay=P.FloatProperty(name='Preview Delay',description='Seconds after last change before rebuilding preview',default=.5,min=.1,max=3,subtype='TIME',update=changed)
    S.obf_ring_intrinsic=P.BoolProperty(name='Follow Ring Width (Open Bands)',description='Use surface distance between two open boundary loops rather than projected radius',default=True,update=changed)
    S.obf_ring_pattern=P.EnumProperty(name='Ring Pattern',items=[('OFF','Off (Original Modes)','Use original generation'),('MIX','Mixed: Outer Loops + Inner Radial','Concentric outer branches and radial inner branches'),('LOOPS','Concentric Loops','Continuous rings around opening'),('RADIAL','Radial','Branches across ring width')],default='OFF',update=changed)
    S.obf_ring_axis=P.EnumProperty(name='Ring Axis (Local)',items=[(a,a,'Local ring normal') for a in ('X','Y','Z')],default='Z',update=changed)
    S.obf_ring_ellipse=P.BoolProperty(name='Fit Elliptical Ring',default=True,update=changed)
    S.obf_ring_side=P.EnumProperty(name='Ring Side',items=[('ALL','Both Sides','Entire mesh'),('POS','Positive Axis Side','Only positive half'),('NEG','Negative Axis Side','Only negative half')],default='ALL',update=changed)
    S.obf_ring_inner=P.FloatProperty(name='Inner Radial Zone',description='Fraction of radial width assigned to inner radial branches',default=.30,min=.01,max=.99,subtype='FACTOR',update=changed)
    S.obf_snap_surface=P.BoolProperty(name='Lock Branches to Selected Surface',description='Snap every ring center to evaluated mesh in both view and annotation modes. Overrides straight mode, conform strength, and extensions; offset follows local normals',default=True,update=changed)
    S.obf_guide_strength=P.FloatProperty(name='Guide Strength',default=1,min=0,max=1,update=changed)
    S.obf_guide_mode=P.BoolProperty(name='From Annotation',default=False,update=changed)
    S.obf_guide_smooth=P.IntProperty(name='Guide Smoothing',default=2,min=0,max=8,update=changed)
    S.obf_guide_reverse=P.BoolProperty(name='Reverse Guide Direction',default=False,update=changed)
    S.obf_direction_lock=P.BoolProperty(name='Direction Lock / Anti U-Turn',default=True,update=changed)
    S.obf_max_bend=P.FloatProperty(name='Maximum Corner Angle',description='Split branches at sharper changes in direction',subtype='ANGLE',default=math.radians(120),min=math.radians(5),max=math.pi,update=changed)
    S.obf_clip=P.BoolProperty(name='Clip Ends to Surface',description='Limit centerline length to the original intersection',default=True,update=changed)
    S.obf_conform=P.FloatProperty(name='Surface Conform Strength',default=1,min=0,max=1,update=changed)
    S.obf_follow=P.BoolProperty(name='Follow Surface',default=True,update=changed)
    S.obf_adaptive=P.BoolProperty(name='Adaptive Fill',default=True,update=changed)
    S.obf_offset=P.FloatProperty(name='Surface Offset (0 = On Surface)',default=0,subtype='DISTANCE',unit='LENGTH',update=changed)
    S.obf_min_length=P.FloatProperty(name='Minimum Branch Length',default=0,min=0,subtype='DISTANCE',unit='LENGTH',update=changed)
    S.obf_extension=P.FloatProperty(name='Edge Extension',default=0,min=0,subtype='DISTANCE',unit='LENGTH',update=changed)
    S.obf_natural=P.BoolProperty(name='Natural Branch Look',default=True,update=changed)
    S.obf_taper=P.FloatProperty(name='Taper',default=.22,min=0,max=.85,update=changed)
    S.obf_irregularity=P.FloatProperty(name='Thickness Irregularity',default=.23,min=0,max=.8,update=changed)
    S.obf_bark=P.FloatProperty(name='Bark Relief',default=.14,min=0,max=.6,update=changed)
    S.obf_bend=P.FloatProperty(name='Natural Bend',description='Bend amplitude scales with branch length (3.5% per unit, minimum 1.5 radii); surface lock projects lateral bends onto the mesh',default=0,min=0,max=4,update=changed)
    S.obf_seed=P.IntProperty(name='Random Seed',default=1,min=0,max=999999,update=changed)
    S.obf_view_mode=P.BoolProperty(name='Orientation From View',default=True,update=changed)
    S.obf_view_valid=P.BoolProperty(default=False)
    S.obf_view_right=P.FloatVectorProperty(size=3,default=(1,0,0))
    S.obf_view_up=P.FloatVectorProperty(size=3,default=(0,0,1))
    S.obf_auto_size=P.BoolProperty(name='Automatic Size',default=True,update=changed)
    S.obf_diameter=P.FloatProperty(name='Branch Diameter',description='Base outside diameter, multiplied by Branch Scale',default=.04,min=.0001,subtype='DISTANCE',unit='LENGTH',update=changed)
    S.obf_radial=P.IntProperty(name='Radial Subdivision',description='Number of sides around each branch',default=12,min=3,max=128,update=changed)
    S.obf_segments=P.IntProperty(name='Length Subdivision',description='Number of segments along each branch',default=1,min=1,max=128,update=changed)
    S.obf_scale=P.FloatProperty(name='Branch Scale',default=1,min=.05,max=10,update=changed)
    S.obf_length=P.FloatProperty(name='Length Scale',default=1,min=.05,max=3,update=changed)
    S.obf_orientation=P.EnumProperty(name='Orientation',items=[('ACROSS','Across (Automatic)','Connect long edges'),('ALONG','Along','Connect short end edges')],default='ACROSS',update=changed)
    S.obf_angle=P.FloatProperty(name='Diagonal Angle',subtype='ANGLE',default=0,min=-1.04719755,max=1.04719755,update=changed)
    S.obf_auto_gap=P.BoolProperty(name='Automatic Gap',default=True,update=changed)
    S.obf_gap=P.FloatProperty(name='Branch Gap',description='Positive = clear gap; zero = nominal contact; negative = overlap. Minimum effective gap is -90% of branch diameter.',default=.02,min=-1000000.0,max=1000000.0,soft_min=-.1,soft_max=.1,subtype='NONE',unit='NONE',precision=5,step=1,update=changed)
    S.obf_gap_mode=P.EnumProperty(name='Gap Mode',items=[('GAP','Gap','Signed gap in Blender units'),('OVERLAP','Overlap','Reduce spacing by percentage of diameter')],default='OVERLAP',update=changed)
    S.obf_overlap_percent=P.FloatProperty(name='Overlap %',default=20,min=0,max=90,precision=1,update=changed)
    S.obf_hide=P.BoolProperty(name='Hide Source on Apply',default=True)
    S.obf_live=P.BoolProperty(default=False)
    S.obf_source=P.PointerProperty(type=bpy.types.Object)
    S.obf_preview_object=P.PointerProperty(type=bpy.types.Object)
    S.obf_status=P.StringProperty(default='')
    missing=[name for name in props if not hasattr(S,name)]
    if missing: raise RuntimeError('Missing BranchFlow properties: '+', '.join(missing))
    for cls in classes: bpy.utils.register_class(cls)
def unregister():
    _pending.clear()
    if bpy.app.timers.is_registered(preview_timer): bpy.app.timers.unregister(preview_timer)
    for cls in reversed(classes): bpy.utils.unregister_class(cls)
    for scene in bpy.data.scenes:
        if hasattr(scene,"obf_live") and hasattr(scene,"obf_preview_object"):
            scene.obf_live=False; clear_preview(scene)
    for prop in props:
        if hasattr(bpy.types.Scene,prop): delattr(bpy.types.Scene,prop)
if __name__=='__main__': register()
