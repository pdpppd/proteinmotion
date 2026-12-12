//! Raster path for Preview and Base. An Asset lives as long as its scene object.
//! Camera motion and keyframe interpolation only touch the small uniform blocks.
use super::*;
use crate::geometry::rows;
use std::sync::{Arc, OnceLock};
#[path = "grid.rs"]
mod grid;
use grid::{Grid, GridPipelines};

const POST: &str = include_str!("resolve.wgsl");
const DEPTH: TextureFormat = TextureFormat::Depth32Float;
const HDR: TextureFormat = TextureFormat::Rgba16Float;
const REVEAL: TextureFormat = TextureFormat::R8Unorm;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Ribbon,
    Bond,
    Sphere,
    Surface,
    Base,
    Mesh,
    Tunnel,
    Glow,
    Grid,
}

#[derive(Clone)]
struct Mesh {
    vertex: Buffer,
    index: Buffer,
    count: u32,
    reference: Option<BindGroup>,
}

impl Mesh {
    fn new(d: &Device, vertices: &[u8], indices: &[u8]) -> Self {
        Self {
            vertex: buffer(d, vertices, BufferUsages::VERTEX),
            index: buffer(d, indices, BufferUsages::INDEX),
            count: (indices.len() / 4) as u32,
            reference: None,
        }
    }

    fn sweep(d: &Device, steps: u32, sides: u32) -> Self {
        let mut vertices = Vec::new();
        let mut indices = Vec::new();
        for i in 0..=steps {
            for j in 0..=sides {
                vertices.push([i as f32 / steps as f32, j as f32 / sides as f32]);
                if i < steps && j < sides {
                    let a = i * (sides + 1) + j;
                    let b = a + sides + 1;
                    indices.extend([a, b, a + 1, a + 1, b, b + 1]);
                }
            }
        }
        Self::new(d, cast_slice(&vertices), cast_slice(&indices))
    }
}

struct Part {
    uniform: Buffer,
    group: BindGroup,
}

#[pyclass]
pub(super) struct Asset {
    device: Device,
    queue: Queue,
    layout: BindGroupLayout,
    reference: BindGroupLayout,
    field: Arc<GridPipelines>,
    grid: Option<Grid>,
    buffers: [Option<Buffer>; 7],
    counts: [u32; 7],
    parts: [Option<Part>; 8],
    meshes: [Option<Mesh>; 8],
    #[pyo3(get)]
    uploads: u64,
}

#[pyclass]
pub(super) struct Draw {
    device: Device,
    group: BindGroup,
    mesh: Option<Mesh>,
    kind: Kind,
    instances: u32,
    transparent: bool,
}

impl Asset {
    pub fn new(engine: &Engine, raster: &Raster) -> Self {
        Self {
            device: engine.device.clone(),
            queue: engine.queue.clone(),
            layout: raster.object.clone(),
            reference: raster.reference.clone(),
            field: raster.field.clone(),
            grid: None,
            buffers: Default::default(),
            counts: [0; 7],
            parts: Default::default(),
            meshes: Default::default(),
            uploads: 0,
        }
    }
}

#[pymethods]
impl Asset {
    #[pyo3(signature=(params,inputs,transparent))]
    fn density(
        &mut self,
        params: &[u8],
        inputs: Option<(&[u8], &[u8], &[u8])>,
        transparent: bool,
    ) -> PyResult<Draw> {
        self.draw_grid(params, inputs, transparent)
    }

    // Seven storage slots in molecule.wgsl. Empty chains and absent bonds still
    // need a valid binding. Reuse allocations when just the contents change.
    fn upload(&mut self, slot: usize, data: &[u8]) -> PyResult<()> {
        let strides = [32, 32, 16, 8, 80, 32, 96];
        if slot >= 7
            || !data.len().is_multiple_of(strides[slot])
            || data.len() as u64 > self.device.limits().max_storage_buffer_binding_size
        {
            return Err(error("Invalid molecule storage buffer"));
        }
        self.counts[slot] = (data.len() / strides[slot]) as u32;
        let bytes = if data.is_empty() { &[0u8; 96] } else { data };
        if let Some(buf) = self.buffers[slot]
            .as_ref()
            .filter(|b| b.size() == bytes.len() as u64)
        {
            self.queue.write_buffer(buf, 0, bytes);
        } else {
            self.buffers[slot] = Some(buffer(
                &self.device,
                bytes,
                BufferUsages::STORAGE | BufferUsages::COPY_DST,
            ));
            self.parts = Default::default();
        }
        self.uploads += 1;
        Ok(())
    }

    #[pyo3(signature=(part,vertices,indices,reference=None))]
    fn mesh(
        &mut self,
        part: usize,
        vertices: &[u8],
        indices: &[u8],
        reference: Option<&[u8]>,
    ) -> PyResult<()> {
        let stride = match part {
            2 => 72,
            3..=6 => 56,
            7 => 36,
            _ => return Err(error("Unknown mesh type")),
        };
        let d = &self.device;
        if !vertices.len().is_multiple_of(stride)
            || !indices.len().is_multiple_of(12)
            || rows::<u32>(indices)?
                .iter()
                .any(|&i| i as usize >= vertices.len() / stride)
            || vertices.len().max(indices.len()) as u64 > d.limits().max_buffer_size
        {
            return Err(error("Invalid indexed mesh"));
        }
        let mut mesh = Mesh::new(d, vertices, indices);
        if part == 2 {
            let data = reference.ok_or_else(|| error("A surface requires reference positions"))?;
            if data.len() != 16 * self.counts[0] as usize || data.is_empty() {
                return Err(error("Invalid reference positions"));
            }
            let positions = buffer(d, data, BufferUsages::STORAGE);
            mesh.reference = Some(bind(
                d,
                self.reference.clone(),
                &[positions.as_entire_binding()],
            ));
        }
        self.meshes[part] = Some(mesh);
        self.uploads += 1;
        Ok(())
    }

    // Part 0 contains both atom impostors and bonds. Part 1 is the swept
    // backbone. The remaining parts use indexed vertex buffers.
    fn draws(&mut self, part: usize, params: &[u8], transparent: bool) -> PyResult<Vec<Draw>> {
        if part >= 8 || params.len() != 112 {
            return Err(error("Invalid object parameters"));
        }
        if part != 7
            && (self.buffers.iter().any(Option::is_none)
                || [1, 2, 5, 6]
                    .iter()
                    .any(|&i| self.counts[i] != self.counts[0]))
        {
            return Err(error("Missing or inconsistent atom data"));
        }
        let mesh = self.meshes[part].as_ref();
        if part >= 2 && mesh.is_none_or(|m| m.count == 0) {
            return Ok(vec![]);
        }
        let p = self.parts[part].get_or_insert_with(|| {
            let uniform = buffer(
                &self.device,
                params,
                BufferUsages::UNIFORM | BufferUsages::COPY_DST,
            );
            let placeholder = if part == 7 {
                Some(buffer(&self.device, &[0; 96], BufferUsages::STORAGE))
            } else {
                None
            };
            let mut entries = vec![uniform.as_entire_binding()];
            for slot in &self.buffers {
                entries.push(
                    slot.as_ref()
                        .or(placeholder.as_ref())
                        .unwrap()
                        .as_entire_binding(),
                );
            }
            let group = bind(&self.device, self.layout.clone(), &entries);
            Part { uniform, group }
        });
        self.queue.write_buffer(&p.uniform, 0, params);
        let mut draws = vec![];
        let mut add = |kind, instances| {
            if instances > 0 {
                draws.push(Draw {
                    device: self.device.clone(),
                    kind,
                    instances,
                    group: p.group.clone(),
                    mesh: mesh.cloned(),
                    transparent,
                });
            }
        };
        match part {
            0 => {
                add(Kind::Bond, self.counts[3]);
                if rows::<f32>(params)?[23] > 0. {
                    add(Kind::Sphere, self.counts[0]);
                }
            }
            1 => add(Kind::Ribbon, self.counts[4]),
            2 => add(Kind::Surface, 1),
            7 => add(Kind::Mesh, 1),
            _ => add(Kind::Base, 1),
        }
        Ok(draws)
    }
}

fn layout(d: &Device, kinds: &[BufferBindingType]) -> BindGroupLayout {
    let entries: Vec<_> = kinds
        .iter()
        .enumerate()
        .map(|(i, &ty)| BindGroupLayoutEntry {
            binding: i as u32,
            visibility: ShaderStages::VERTEX_FRAGMENT,
            ty: BindingType::Buffer {
                ty,
                has_dynamic_offset: false,
                min_binding_size: None,
            },
            count: None,
        })
        .collect();
    d.create_bind_group_layout(&BindGroupLayoutDescriptor {
        label: None,
        entries: &entries,
    })
}

pub(super) struct Raster {
    camera: Buffer,
    camera_group: BindGroup,
    object: BindGroupLayout,
    reference: BindGroupLayout,
    module: ShaderModule,
    field: Arc<GridPipelines>,
    layouts: [PipelineLayout; 4],
    pipes: [OnceLock<RenderPipeline>; 18],
    grid: Mesh,
    msaa: u32,
    color: TextureFormat,
    scene: TextureView,
    depth: TextureView,
    accum: TextureView,
    reveal: TextureView,
    post: RenderPipeline,
    post_group: BindGroup,
    settings: Buffer,
}

fn resolve_shader(preview: bool, msaa: u32, scale: u32) -> String {
    let source = POST
        .replace(
            "const PREVIEW = false;",
            &format!("const PREVIEW = {preview};"),
        )
        .replace("const SAMPLES = 4;", &format!("const SAMPLES = {msaa};"))
        .replace("const SCALE = 1;", &format!("const SCALE = {scale};"));
    if msaa == 1 {
        source.replace("multisampled_2d", "2d")
    } else {
        source
    }
}

impl Raster {
    pub fn new(
        d: &Device,
        mut size: Extent3d,
        shader: &str,
        preview: bool,
        msaa: u32,
        scale: u32,
    ) -> PyResult<Self> {
        if !matches!(msaa, 1 | 4)
            || !(1..=4).contains(&scale)
            || size.width.max(size.height) * scale > d.limits().max_texture_dimension_2d
        {
            return Err(error("Invalid raster sample count or image size"));
        }
        size.width *= scale;
        size.height *= scale;
        let target = |format| {
            d.create_texture(&TextureDescriptor {
                label: None,
                size,
                mip_level_count: 1,
                sample_count: msaa,
                dimension: TextureDimension::D2,
                format,
                usage: TextureUsages::RENDER_ATTACHMENT | TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            })
            .create_view(&Default::default())
        };
        let color = if preview { FORMAT } else { HDR };
        let (scene, depth, accum, reveal) =
            (target(color), target(DEPTH), target(HDR), target(REVEAL));
        let uniform = BufferBindingType::Uniform;
        let read = BufferBindingType::Storage { read_only: true };
        let view = layout(d, &[uniform]);
        let object = layout(d, &[uniform, read, read, read, read, read, read, read]);
        let reference = layout(d, &[read]);
        let camera = buffer(d, &[0; 224], BufferUsages::UNIFORM | BufferUsages::COPY_DST);
        let camera_group = bind(d, view.clone(), &[camera.as_entire_binding()]);
        let field = GridPipelines::new(d);
        let layouts = std::array::from_fn(|i| {
            if i == 3 {
                return d.create_pipeline_layout(&PipelineLayoutDescriptor {
                    bind_group_layouts: &[Some(&view), None, None, Some(&field.layout)],
                    ..Default::default()
                });
            }
            d.create_pipeline_layout(&PipelineLayoutDescriptor {
                bind_group_layouts: &[Some(&view), Some(&object), Some(&reference)][..=i],
                ..Default::default()
            })
        });
        let module = d.create_shader_module(ShaderModuleDescriptor {
            label: Some("molecules"),
            source: ShaderSource::Wgsl(shader.into()),
        });
        let grid = if preview {
            Mesh::sweep(d, 4, 8)
        } else {
            Mesh::sweep(d, 10, 16)
        };
        let settings = buffer(d, &[0; 96], BufferUsages::UNIFORM | BufferUsages::COPY_DST);
        let post = graphics(d, &resolve_shader(preview, msaa, scale), "", &[], 0);
        let post_group = bind(
            d,
            post.get_bind_group_layout(0),
            &[
                settings.as_entire_binding(),
                BindingResource::TextureView(&scene),
                BindingResource::TextureView(&depth),
                BindingResource::TextureView(&accum),
                BindingResource::TextureView(&reveal),
            ],
        );
        Ok(Self {
            camera,
            camera_group,
            object,
            reference,
            module,
            field,
            layouts,
            pipes: Default::default(),
            grid,
            msaa,
            color,
            scene,
            depth,
            accum,
            reveal,
            post,
            post_group,
            settings,
        })
    }

    // Most scenes need only two or three of these pipelines. Compile once on
    // first use, including when seeking directly into a fade or a cutaway.
    fn pipeline(&self, d: &Device, k: Kind, oit: bool) -> &RenderPipeline {
        self.pipes[k as usize * 2 + oit as usize].get_or_init(|| self.build_pipeline(d, k, oit))
    }

    fn build_pipeline(&self, d: &Device, k: Kind, oit: bool) -> RenderPipeline {
        use Kind::*;
        let (v, f, stride, attrs): (_, _, u64, &[VertexAttribute]) = match k {
            Ribbon => ("ribbon", "surface", 8, &vertex_attr_array![0=>Float32x2]),
            Bond => ("bond", "bond", 0, &[]),
            Sphere => ("sphere", "sphere", 0, &[]),
            Surface => (
                "mesh",
                "mesh",
                72,
                &vertex_attr_array![0=>Float32x3,1=>Float32x3,2=>Uint32x4,3=>Float32x4,4=>Float32x3,5=>Uint32],
            ),
            Base => (
                "base",
                "surface",
                56,
                &vertex_attr_array![0=>Float32x3,1=>Float32x3,2=>Float32x3,3=>Uint32,4=>Uint32x3,5=>Uint32],
            ),
            Mesh => (
                "density",
                "density",
                36,
                &vertex_attr_array![0=>Float32x3,1=>Float32x3,2=>Float32x3],
            ),
            Tunnel => ("tunnel", "tunnel", 0, &[]),
            Grid => ("grid", "grid", 0, &[]),
            Glow => (
                "glow",
                "glow",
                32,
                &vertex_attr_array![0=>Float32x3,1=>Float32x3,2=>Float32x2],
            ),
        };
        let vertex = [VertexBufferLayout {
            array_stride: stride,
            step_mode: if k == Glow {
                VertexStepMode::Instance
            } else {
                VertexStepMode::Vertex
            },
            attributes: attrs,
        }];
        let add = BlendComponent {
            src_factor: BlendFactor::One,
            dst_factor: BlendFactor::One,
            operation: BlendOperation::Add,
        };
        let reveal = BlendComponent {
            src_factor: BlendFactor::Zero,
            dst_factor: BlendFactor::OneMinusSrc,
            operation: BlendOperation::Add,
        };
        let target = |format, blend| {
            Some(ColorTargetState {
                format,
                blend,
                write_mask: ColorWrites::ALL,
            })
        };
        let targets = if oit {
            vec![
                target(
                    HDR,
                    Some(BlendState {
                        color: add,
                        alpha: add,
                    }),
                ),
                target(
                    REVEAL,
                    Some(BlendState {
                        color: reveal,
                        alpha: reveal,
                    }),
                ),
            ]
        } else {
            vec![target(
                self.color,
                (k == Glow).then_some(BlendState {
                    color: add,
                    alpha: add,
                }),
            )]
        };
        let layout = match k {
            Glow | Tunnel => 0,
            Surface => 2,
            Grid => 3,
            _ => 1,
        };
        d.create_render_pipeline(&RenderPipelineDescriptor {
            label: Some(v),
            layout: Some(&self.layouts[layout]),
            cache: None,
            multiview_mask: None,
            vertex: VertexState {
                module: &self.module,
                entry_point: Some(&format!("{v}_vertex")),
                compilation_options: Default::default(),
                buffers: if stride > 0 { &vertex } else { &[] },
            },
            primitive: PrimitiveState {
                cull_mode: (k == Base).then_some(Face::Back),
                ..Default::default()
            },
            depth_stencil: Some(DepthStencilState {
                format: DEPTH,
                depth_write_enabled: Some(!oit && k != Glow),
                depth_compare: Some(if oit || k == Glow {
                    CompareFunction::GreaterEqual
                } else {
                    CompareFunction::Greater
                }),
                stencil: Default::default(),
                bias: Default::default(),
            }),
            multisample: MultisampleState {
                count: self.msaa,
                ..Default::default()
            },
            fragment: Some(FragmentState {
                module: &self.module,
                entry_point: Some(&format!(
                    "{f}_{}",
                    if oit { "transparent" } else { "fragment" }
                )),
                compilation_options: Default::default(),
                targets: &targets,
            }),
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub fn draw(
        &self,
        engine: &Engine,
        encoder: &mut CommandEncoder,
        output: &TextureView,
        frame: &Frame,
        camera: &[u8],
        settings: &[u8],
        draws: &[PyRef<'_, Draw>],
        glow: &[u8],
    ) -> PyResult<()> {
        let d = &engine.device;
        if camera.len() != 224
            || settings.len() != 96
            || !glow.len().is_multiple_of(32)
            || draws.iter().any(|draw| draw.device != *d)
        {
            return Err(error("Invalid raster frame or foreign GPU resource"));
        }
        let c = rows::<f32>(camera)?;
        let tunnel = c[40] > 0. && c[41] > c[36] + 1.;
        let partial = tunnel || draws.iter().any(|draw| draw.transparent);
        let bg = Color {
            r: c[20] as f64,
            g: c[21] as f64,
            b: c[22] as f64,
            a: 1.,
        };
        let mut params = bytemuck::pod_read_unaligned::<[f32; 24]>(settings);
        params[3] = u8::from(partial) as f32;
        engine.queue.write_buffer(&self.camera, 0, camera);
        engine
            .queue
            .write_buffer(&self.settings, 0, cast_slice(&params));
        let attachment = |view, clear| {
            Some(RenderPassColorAttachment {
                view,
                resolve_target: None,
                depth_slice: None,
                ops: Operations {
                    load: LoadOp::Clear(clear),
                    store: StoreOp::Store,
                },
            })
        };
        for oit in [false, true] {
            if oit && !partial {
                break;
            }
            let targets = if oit {
                vec![
                    attachment(&self.accum, Color::TRANSPARENT),
                    attachment(&self.reveal, Color::WHITE),
                ]
            } else {
                vec![attachment(&self.scene, bg)]
            };
            let mut pass = encoder.begin_render_pass(&RenderPassDescriptor {
                color_attachments: &targets,
                depth_stencil_attachment: Some(RenderPassDepthStencilAttachment {
                    view: &self.depth,
                    depth_ops: Some(Operations {
                        load: if oit { LoadOp::Load } else { LoadOp::Clear(0.) },
                        store: StoreOp::Store,
                    }),
                    stencil_ops: None,
                }),
                ..Default::default()
            });
            pass.set_bind_group(0, &self.camera_group, &[]);
            for draw in draws {
                if oit && !draw.transparent {
                    continue;
                }
                pass.set_pipeline(self.pipeline(d, draw.kind, oit));
                pass.set_bind_group(
                    if draw.kind == Kind::Grid { 3 } else { 1 },
                    &draw.group,
                    &[],
                );
                match draw.kind {
                    Kind::Grid => pass.draw(0..3, 0..1),
                    Kind::Sphere => pass.draw(0..6, 0..draw.instances),
                    Kind::Bond => pass.draw(0..72, 0..draw.instances),
                    _ => {
                        let mesh = draw.mesh.as_ref().unwrap_or(&self.grid);
                        if let Some(group) = &mesh.reference {
                            pass.set_bind_group(2, group, &[]);
                        }
                        pass.set_vertex_buffer(0, mesh.vertex.slice(..));
                        pass.set_index_buffer(mesh.index.slice(..), IndexFormat::Uint32);
                        pass.draw_indexed(0..mesh.count, 0, 0..draw.instances);
                    }
                }
            }
            if oit && tunnel {
                pass.set_pipeline(self.pipeline(d, Kind::Tunnel, true));
                pass.draw(0..72 * 64 * 6, 0..1);
            }
            if !oit && !glow.is_empty() {
                let vertices = buffer(d, glow, BufferUsages::VERTEX);
                pass.set_pipeline(self.pipeline(d, Kind::Glow, false));
                pass.set_vertex_buffer(0, vertices.slice(..));
                pass.draw(0..6, 0..glow.len() as u32 / 32);
            }
        }
        let mut pass = encoder.begin_render_pass(&RenderPassDescriptor {
            color_attachments: &[Some(RenderPassColorAttachment {
                view: &engine.multisample,
                resolve_target: Some(output),
                depth_slice: None,
                ops: Operations {
                    load: LoadOp::Clear(Color::BLACK),
                    store: StoreOp::Discard,
                },
            })],
            ..Default::default()
        });
        pass.set_pipeline(&self.post);
        pass.set_bind_group(0, &self.post_group, &[]);
        pass.draw(0..3, 0..1);
        for overlay in &frame.overlays {
            engine.overlay(&mut pass, overlay);
        }
        Ok(())
    }
}

#[test]
fn validate_resolve_variants() {
    for (preview, samples, scale) in [(true, 1, 1), (false, 1, 2), (false, 4, 1)] {
        let src = resolve_shader(preview, samples, scale);
        let shader = naga::front::wgsl::parse_str(&src)
            .unwrap_or_else(|e| panic!("{}", e.emit_to_string(&src)));
        naga::valid::Validator::new(
            naga::valid::ValidationFlags::all(),
            naga::valid::Capabilities::all(),
        )
        .validate(&shader)
        .unwrap();
    }
}
