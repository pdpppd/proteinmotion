// Apply the display transform only to the
// premultiplied subject. Background and vector overlays keep exact sRGB.
struct Camera {
    frame: vec4f, eye: vec4f, forward: vec4f, right: vec4f, up: vec4f,
    background: vec4f, fog: vec4f,
}
@group(0) @binding(0) var<uniform> cam: Camera;
@group(0) @binding(1) var<storage,read> film: array<vec4f>;

@vertex fn vertex(@builtin(vertex_index) i:u32)->@builtin(position) vec4f {
    let p=array<vec2f,3>(vec2f(-1,-1),vec2f(3,-1),vec2f(-1,3));
    return vec4f(p[i],0,1);
}
fn pixel(p:vec2i)->vec4f {
    let xy=vec2u(clamp(p,vec2i(0),vec2i(cam.frame.xy)-1));
    return film[xy.y*u32(cam.frame.x)+xy.x];
}
fn display(c:vec3f)->vec3f {
    // Compress bright highlights gradually and leave the midtones linear.
    let high=max(vec3f(0.),c-0.55);
    let x=min(c,vec3f(0.55))+0.45*high/(high+0.45);
    return select(x*12.92,1.055*pow(x,vec3f(1./2.4))-0.055,x>vec3f(0.0031308));
}
@fragment fn fragment(@builtin(position) pos:vec4f)->@location(0) vec4f {
    let p=vec2i(pos.xy);
    let color=pixel(p);
    if color.w<=0. {return vec4f(cam.background.rgb,1);}
    let rgb=display(color.rgb/max(color.w,0.00001));
    return vec4f(mix(cam.background.rgb,rgb,clamp(color.w,0.,1.)),1.);
}
