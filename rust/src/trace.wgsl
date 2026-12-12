enable wgpu_ray_query;

// Positions, focus distance and pupil radius are in scene Å. Every ray uses
// the same acceleration structure, including shadows and indirect bounces.
struct Camera {
    frame: vec4f, eye: vec4f, forward: vec4f, right: vec4f, up: vec4f,
    background: vec4f, fog: vec4f, cut: vec4f, axis: vec4f, shape: vec4f,
    rim: vec4f, lights: vec4f, bounds: vec4f,
}
struct Material { info: vec4u, start: vec4f, end: vec4f }
struct Attribute { normal: vec3f, color: u32 }
@group(0) @binding(0) var<uniform> cam: Camera;
@group(0) @binding(1) var scene: acceleration_structure;
@group(0) @binding(2) var<storage,read> items: array<Material>;
@group(0) @binding(3) var<storage,read> attrs: array<Attribute>;
@group(0) @binding(4) var<storage,read> indices: array<u32>;
@group(0) @binding(5) var<storage,read> opacity: array<f32>;
@group(0) @binding(6) var<storage,read_write> film: array<vec4f>;

@group(0) @binding(7) var<storage,read_write> guide: array<vec2f>;

const PI = 3.14159265;
const EPS = 0.001;
fn hash(v: u32) -> u32 {
    var x = v;
    x = (x ^ (x >> 16u)) * 0x7feb352du;
    x = (x ^ (x >> 15u)) * 0x846ca68bu;
    return x ^ (x >> 16u);
}
fn rand(seed: ptr<function,u32>) -> f32 {
    *seed = *seed + 0x9e3779b9u;
    return f32(hash(*seed) >> 8u) / 16777216.0;
}
fn disk(u: vec2f) -> vec2f {
    let angle = 2.0 * PI * u.y;
    return sqrt(u.x) * vec2f(cos(angle),sin(angle));
}
fn frame(n: vec3f, p: vec2f) -> vec3f {
    let axis = select(vec3f(0,1,0), vec3f(1,0,0), abs(n.y)>0.9);
    let u = normalize(cross(n,axis));
    return u*p.x + cross(n,u)*p.y;
}
fn linear(c: vec3f) -> vec3f {
    return select(c/12.92,pow((c+0.055)/1.055,vec3f(2.4)),c>vec3f(0.04045));
}

fn cutaway(p: vec3f, flags: u32) -> f32 {
    if cam.axis.w<=0.0 || (flags&4u)!=0u {return 0.0;}
    let keep = cam.cut.w * select(1.0,cam.shape.x,(flags&1u)!=0u);
    var d = p-cam.cut.xyz;
    var h = dot(d,cam.axis.xyz);
    var radius = cam.axis.w;
    if cam.shape.w<0.5 {
        let dist = distance(cam.eye.xyz,cam.cut.xyz);
        radius *= max(0.0,1.0-h/max(0.0001,dist));
    }
    let r = length(d-h*cam.axis.xyz);
    let inner = radius*(1.0-cam.shape.y);
    return (1.0-smoothstep(inner,max(inner+0.00001,radius),r))*smoothstep(keep,keep+max(cam.shape.z,0.00001),h);
}

struct Hit { p: vec3f, n: vec3f, albedo: vec3f, emission: f32, t: f32 }
// A rejected alpha sample continues from the next distance along the same ray.
// This keeps transparency, cutaways and shadow silhouettes consistent.
fn intersect(o: vec3f, d: vec3f, seed: ptr<function,u32>, shadow: bool) -> Hit {
    var near = EPS;
    var hit: Hit;
    for(var layer=0; layer<64; layer++){
        var q: ray_query;
        rayQueryInitialize(&q,scene,RayDesc(0u,255u,near,1e7,o,d));
        // All BLAS contain only opaque triangles, so one traversal completes the query.
        let proceeded = rayQueryProceed(&q);
        let h = rayQueryGetCommittedIntersection(&q);
        if h.kind==RAY_QUERY_INTERSECTION_NONE {break;}
        let item = items[h.instance_index];
        let kind = item.info.x;
        let p = o + d*h.t;
        let cut = cutaway(p,item.info.w);
        let face = item.info.z + h.primitive_index;
        var a = item.start.w;
        var wall_color=vec3f(0.);
        var ring=false;
        if kind==4u {
            // The tunnel marks depth without casting shadows on the molecule.
            if shadow { near=h.t+EPS; continue; }
            let local=h.world_to_object*vec4f(p,1.);
            let height=item.start.x;
            let below=clamp(1.-local.z,0.,1.)*height;
            let spacing=item.start.y;
            let k=round(below/spacing);
            let major=(u32(k)&1u)==0u;
            let pixel=2.*distance(cam.eye.xyz,cam.cut.xyz)*cam.eye.w/cam.frame.y;
            ring=k>0. && k*spacing<=height && abs(below-k*spacing)<pixel*select(1.2,2.,major);
            wall_color=mix(vec3f(0.42,0.62,0.78),vec3f(0.95,0.73,0.40),below/height);
            if ring {
                a=min(0.9,a*0.6+select(0.4,0.6,major));
                wall_color=wall_color*0.45+select(0.4,0.55,major);
            } else {
                let n=normalize(h.object_to_world*vec4f(local.xy,0.,0.));
                let ends=smoothstep(0.,2.,below)*smoothstep(0.,2.,height-below);
                a *= (1.-0.65*abs(dot(n,d)))*ends*smoothstep(4.,22.,h.t);
            }
        }
        if kind==0u {a=opacity[face];}
        if kind==3u {a=select(0.23,0.0,shadow);}
        a *= 1.0-cut;
        if a<1.0 && rand(seed)>=a {near=h.t+EPS; continue;}
        hit.t=h.t;
        if shadow {return hit;}
        hit.p=p;
        var normal:vec3f;
        var rgb = item.start.xyz;
        if kind==0u {
            let v0=attrs[item.info.y+indices[face*3u]];
            let v1=attrs[item.info.y+indices[face*3u+1u]];
            let v2=attrs[item.info.y+indices[face*3u+2u]];
            let b=h.barycentrics;
            let w=1.0-b.x-b.y;
            normal=v0.normal*w+v1.normal*b.x+v2.normal*b.y;
            rgb=unpack4x8unorm(v0.color).rgb*w+unpack4x8unorm(v1.color).rgb*b.x+unpack4x8unorm(v2.color).rgb*b.y;
            if (item.info.w&2u)!=0u {hit.emission=1.0;}
        } else {
            normal=h.world_to_object*vec4f(p,1);
            if kind==2u {
                rgb=mix(rgb,item.end.xyz,clamp(normal.z,0.,1.));
                normal.z=0.;
            }
            if kind==4u {
                rgb=wall_color;
                normal.z=0.;
                if ring {hit.emission=1.;}
            }
            if kind==3u {hit.emission=1.+item.start.w;}
        }
        // Mesh and sphere transforms have uniform scale. The cylinder has a
        // separate axial scale but all of its local normals have zero z.
        var n=h.object_to_world*vec4f(normal,0.);
        if dot(n,n)<1e-14 {n= -d;}
        hit.n=normalize(select(n,-n,dot(n,d)>0.0));
        hit.albedo=linear(mix(rgb,cam.rim.xyz,1.6*cut*(1.0-cut)));
        return hit;
    }
    return hit;
}

// GGX dielectric microfacets, Smith masking and a diffuse substrate.
// Return BRDF * pi * cos(theta) and the GGX sampling density times pi.
fn evaluate(h: Hit, view: vec3f, l: vec3f) -> vec4f {
    let nl=max(dot(h.n,l),0.);
    let nv=max(dot(h.n,view),0.001);
    let halfdir=normalize(view+l);
    let nh=clamp(dot(h.n,halfdir),0.0,1.);
    let vh=max(dot(view,halfdir),0.0001);
    let fresnel=0.04+0.96*pow(max(0.0,1.0-vh),5.0);
    let a=cam.up.w*cam.up.w;
    let den=nh*nh*(a*a-1.0)+1.0;
    let dist=a*a/(den*den);
    let k=a*0.5;
    let spec=dist*fresnel/(4.0*mix(nv,1.,k)*mix(nl,1.,k));
    return vec4f((h.albedo*(1.-fresnel)+spec)*nl,dist*nh/(4.*vh));
}

fn light(hit: Hit, view: vec3f, l: vec3f, seed: ptr<function,u32>) -> vec3f {
    let nl=dot(hit.n,l);
    if nl<=0.0 {return vec3f(0);}
    if intersect(hit.p+hit.n*EPS,l,seed,true).t>0.0 {return vec3f(0);}
    return min(vec3f(5.),evaluate(hit,view,l).rgb);
}

// Mixture sampling gives both glossy reflections and diffuse color bleeding.
// Divide by the combined density, independent of which lobe generated the ray.
fn scatter(h: Hit, view: vec3f, seed: ptr<function,u32>) -> vec3f {
    let uv=vec2f(rand(seed),rand(seed));
    if rand(seed)<0.16 {
        let a=cam.up.w*cam.up.w;
        let cos2=(1.-uv.x)/(1.+(a*a-1.)*uv.x);
        let halfway=frame(h.n,disk(vec2f(max(0.,1.-cos2),uv.y)))+h.n*sqrt(cos2);
        return reflect(-view,halfway);
    }
    return frame(h.n,disk(uv))+h.n*sqrt(1.-uv.x);
}

fn path(origin: vec3f, direction: vec3f, seed: ptr<function,u32>, key: vec3f, rim: vec3f, blur: ptr<function,f32>) -> vec4f {
    var o=origin;
    var d=direction;
    var radiance=vec3f(0.);
    var weight=vec3f(1.);
    var depth=0.;
    for(var bounce=0u;bounce<=u32(cam.frame.w);bounce++){
        let h=intersect(o,d,seed,false);
        if h.t==0. {
            if bounce==0u {return vec4f(0);}
            let sky=mix(vec3f(0.16,0.18,0.23),vec3f(0.55,0.64,0.82),0.5+0.5*dot(d,cam.up.xyz));
            radiance+=weight*sky*cam.lights.z;
            break;
        }
        if bounce==0u {
            depth=h.t;
            let z=max(EPS,dot(h.p-cam.eye.xyz,cam.forward.xyz));
            let radius=cam.right.w*abs(1./z-1./cam.forward.w)*cam.frame.y/(2.*cam.eye.w);
            *blur=smoothstep(1.,7.,radius);
        }
        if h.emission>0. {
            radiance+=weight*h.albedo*h.emission;
            break;
        }
        let main_light=light(h,-d,key,seed)*vec3f(1.,0.91,0.81)*cam.lights.x;
        let edge=light(h,-d,rim,seed)*vec3f(0.61,0.81,1.)*cam.lights.y;
        radiance+=weight*(main_light+edge);
        if bounce==u32(cam.frame.w) {
            // An inexpensive sky fill for direct-only previews.
            if bounce==0u {radiance+=weight*h.albedo*vec3f(0.22,0.25,0.3)*cam.lights.z;}
            break;
        }
        let next=scatter(h,-d,seed);
        let nl=dot(h.n,next);
        if nl<=0.0 {break;}
        let bsdf=evaluate(h,-d,next);
        weight*=bsdf.rgb/mix(nl,bsdf.w,0.16);
        d=next;
        o=h.p+h.n*EPS;
    }
    let fog=cam.fog.z*smoothstep(cam.fog.x,cam.fog.y,depth);
    return vec4f(radiance*cam.background.w,1.)*(1.-fog);
}

@compute @workgroup_size(8,8)
fn trace(@builtin(global_invocation_id) id:vec3u) {
    let size=vec2u(cam.frame.xy);
    if any(id.xy>=size) {return;}
    let index=id.y*size.x+id.x;
    if any(vec2f(id.xy)<cam.bounds.xy) || any(vec2f(id.xy)>cam.bounds.zw) {
        film[index]=vec4f(0.);
        guide[index]=vec2f(0.);
        return;
    }
    var seed=hash(index+1u);
    let shift=vec2f(rand(&seed),rand(&seed));
    let lens=vec2f(rand(&seed),rand(&seed));
    let soft=vec2f(rand(&seed),rand(&seed));
    let back=vec2f(rand(&seed),rand(&seed));
    let f=cam.forward.xyz;
    let r=cam.right.xyz;
    let up=cam.up.xyz;
    let key=normalize(-0.72*r+0.94*up-f);
    let rim=normalize(0.8*r+0.48*up+0.64*f);
    var result=vec4f(0.);
    let first=u32(cam.rim.w);
    var moments=vec2f(0.);
    if first>0u {result=film[index]; moments=guide[index];}
    for(var i=first;i<min(first+32u,u32(cam.frame.z));i++){
        seed=hash(index+hash(i+1u));
        let k=f32(i);
        let jitter=fract(shift+k*vec2f(0.754877666,0.569840296));
        let xy=(vec2f(id.xy)+jitter-cam.frame.xy*0.5)*(2.0*cam.eye.w/cam.frame.y);
        let pupil=disk(fract(lens+k*vec2f(1./cam.frame.z,0.618033989)))*cam.right.w;
        let offset=pupil.x*r+pupil.y*up;
        let dir=normalize(f+r*xy.x-up*xy.y-offset/cam.forward.w);
        let l1=normalize(key+frame(key,disk(fract(soft+k*vec2f(0.41421356,0.73205081)))*cam.lights.w));
        let l2=normalize(rim+frame(rim,disk(fract(back+k*vec2f(0.32471796,0.6823278)))*cam.lights.w*0.72));
        var blur=0.;
        let value=path(cam.eye.xyz+offset,dir,&seed,l1,l2,&blur);
        result+=value/cam.frame.z;
        moments+=vec2f(dot(value,value),blur*value.w)/cam.frame.z;
    }
    if first+32u>=u32(cam.frame.z) {
        moments.x=max(0.,moments.x-dot(result,result))/max(1.,cam.frame.z-1.);
    }
    film[index]=result;
    guide[index]=moments;
}
