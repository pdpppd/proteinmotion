// Edge-aware à trous reconstruction. The first pass reduces sampling variance.
// Wider passes follow defocused surfaces, preserving detail in the focal plane.
// The guides are computed from this frame alone, so arbitrary seeks are safe.
struct Filter { size:vec2u, step:u32, samples:u32 }
@group(0) @binding(0) var<uniform> config: Filter;
@group(0) @binding(1) var<storage,read> source: array<vec4f>;
@group(0) @binding(2) var<storage,read> guide: array<vec2f>;
@group(0) @binding(3) var<storage,read_write> dest: array<vec4f>;

@compute @workgroup_size(8,8)
fn reconstruct(@builtin(global_invocation_id) id:vec3u) {
    if any(id.xy>=config.size) {return;}
    let i=id.y*config.size.x+id.x;
    let color=source[i];
    let g=guide[i];
    let blur=g.y/max(color.w,0.001);
    let wide=config.step>1u;
    if (wide && blur<0.02) || color.w==0. {
        dest[i]=color;
        return;
    }
    let kernel=array<f32,3>(1.,0.667,0.167);
    var sum=vec4f(0.);
    var norm=0.;
    for(var y= -2;y<=2;y++){
        for(var x= -2;x<=2;x++){
            let p=vec2u(clamp(vec2i(id.xy)+i32(config.step)*vec2i(x,y),vec2i(0),vec2i(config.size)-1));
            let j=p.y*config.size.x+p.x;
            let other=source[j];
            let diff=other-color;
            // Use less range smoothing after each pass. Even at low sample
            // counts, avoid averaging the background across an in-focus edge.
            let noise=(g.x+guide[j].x)/f32(config.step*config.step);
            let scale=0.0005+noise*(2.2+1.6*blur)+0.06/f32(config.samples);
            let weight=kernel[abs(x)]*kernel[abs(y)]*exp(-dot(diff,diff)/scale-(10.-7.*blur)*diff.w*diff.w);
            norm+=weight;
            sum+=weight*other;
        }
    }
    dest[i]=mix(color,sum/norm,select(1.,smoothstep(0.,0.8,blur),wide));
}
