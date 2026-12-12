// Resolve coverage, transparent layers, occlusion and the film response together.
// The overlay pass shares this target and stays sharp at every scene resolution.
const PREVIEW = false;
const SAMPLES = 4;
const SCALE = 1;
struct Post {
    frame: vec4f,       // output dimensions, AO, has transparent draws
    lens: vec4f,        // 1/far, 1/near - 1/far, tan(fov/2), vignette
    background: vec4f,  // RGB, shoulder
    effects: vec4f,     // bloom, threshold, radius, halation
    halo: vec4f,        // RGB, threshold
    film: vec4f,        // grain, size, tick/seed, halation radius
}
@group(0) @binding(0) var<uniform> post:Post;
@group(0) @binding(1) var scene:texture_multisampled_2d<f32>;
@group(0) @binding(2) var depth:texture_depth_multisampled_2d;
@group(0) @binding(3) var accum:texture_multisampled_2d<f32>;
@group(0) @binding(4) var reveal:texture_multisampled_2d<f32>;

@vertex fn vertex(@builtin(vertex_index) i:u32)->@builtin(position) vec4f {
    let p=array<vec2f,3>(vec2f(-1,-1),vec2f(3,-1),vec2f(-1,3));
    return vec4f(p[i],0,1);
}

fn resolve(p:vec2i)->vec3f {
    var total=vec3f(0);
    for (var i=0;i<SAMPLES;i++) {
        var c=textureLoad(scene,p,i).rgb;
        if post.frame.w>0.0 {
            let a=textureLoad(accum,p,i);
            let t=textureLoad(reveal,p,i).r;
            c=mix(a.rgb/max(a.w,0.000001),c,t);
        }
        total+=c;
    }
    return total/f32(SAMPLES);
}

fn distance_at(p:vec2i)->f32 {
    return 1.0/(post.lens.x+textureLoad(depth,p,0)*post.lens.y);
}

fn noise(xy:vec2u)->f32 {
    var n=xy.x*0x9e3779b9u+xy.y*0x85ebca6bu+u32(post.film.z)*0xc2b2ae35u;
    n=(n^(n>>16u))*0x7feb352du;
    n=(n^(n>>15u))*0x846ca68bu;
    return f32(n^(n>>16u))/4294967295.0-0.5;
}

@fragment fn fragment(@builtin(position) pos:vec4f)->@location(0) vec4f {
    let origin=vec2i(pos.xy)*SCALE;
    var rgb=vec3f(0);
    for(var j=0;j<SCALE;j++){
        for(var i=0;i<SCALE;i++){rgb+=resolve(origin+vec2i(i,j));}
    }
    rgb/=f32(SCALE*SCALE);
    if PREVIEW { return vec4f(rgb,1); }

    let p=origin+vec2i(SCALE/2);
    let extent=post.frame.xy*f32(SCALE);
    let limit=vec2i(extent)-1;
    let z=distance_at(p);
    let pixels=extent.y/1080.0;
    let unit=2.0*z*post.lens.z/extent.y;
    var occlusion=0.0;
    var glow=vec3f(0);
    var halo=0.0;
    let solid=textureLoad(depth,p,0)>0.0;
    // Pairs of opposite taps cancel the apparent slope across a flat surface.
    let offsets=array<vec2f,6>(vec2f(2,0),vec2f(-2,3),vec2f(-1,-5),
                               vec2f(6,5),vec2f(-10,2),vec2f(7,-13));
    for(var i=0;i<6;i++) {
        let dir=offsets[i]*pixels;
        if solid && post.frame.z>0.0 {
            let delta=vec2i(round(dir));
            let dz=vec2f(z)-vec2f(distance_at(clamp(p+delta,vec2i(0),limit)),
                                  distance_at(clamp(p-delta,vec2i(0),limit)));
            let r=max(length(dir),1.0)*unit;
            let slope=dz*inverseSqrt(dz*dz+vec2f(r*r));
            let nearby=1.0-smoothstep(vec2f(3*r),vec2f(16*r),abs(dz));
            occlusion+=max(dot(slope,nearby)-0.12,0.0);
        }
        for(var side=-1;side<=1;side+=2) {
            let shift=dir*f32(side);
            if post.effects.x>0.0 {
                let q=clamp(p+vec2i(round(shift*post.effects.z)),vec2i(0),limit);
                let light=textureLoad(scene,q,0).rgb;
                let peak=max(max(light.r,light.g),light.b);
                glow+=light*max(peak-post.effects.y,0.0)/max(peak,0.001);
            }
            if post.effects.w>0.0 {
                let q=clamp(p+vec2i(round(shift*post.film.w*0.18)),vec2i(0),limit);
                let l=dot(textureLoad(scene,q,0).rgb,vec3f(0.21,0.72,0.07));
                halo+=max(l-post.halo.w,0.0);
            }
        }
    }
    rgb*=1.0-min(0.6,occlusion*post.frame.z/12.0);
    rgb+=glow*post.effects.x/12.0;
    let source=max(dot(rgb,vec3f(0.21,0.72,0.07))-post.halo.w,0.0);
    rgb+=post.halo.rgb*post.effects.w*max(halo/12.0-source,0.0);
    let peak=max(max(rgb.r,rgb.g),rgb.b);
    let knee=post.background.w;
    if peak>knee {
        let rolled=knee+(1.0-knee)*(1.0-exp(-(peak-knee)/max(1.0-knee,0.00001)));
        rgb*=rolled/peak;
    }
    let v=post.lens.w*pow(length(pos.xy/post.frame.xy-0.5)*1.4,2.5);
    rgb=mix(rgb,post.background.rgb,v);
    if post.film.x>0.0 {
        let l=clamp(dot(rgb,vec3f(0.21,0.72,0.07)),0.0,1.0);
        let grain=noise(vec2u(pos.xy/max(post.film.y*post.frame.y/1080.0,0.25)));
        rgb+=vec3f(grain*post.film.x*6.928*sqrt(l*(1.0-l)));
    }
    return vec4f(rgb,1);
}
