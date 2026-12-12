//! One device, render graph and bounded readback queue per movie.
use crate::geometry::{Frame, Geometry, Overlay, primitives};
use bytemuck::cast_slice;
use glam::{Vec2, Vec3};
use pollster::block_on;
use pyo3::{exceptions::PyRuntimeError, prelude::*, types::PyBytes};
use std::{collections::VecDeque, sync::mpsc};
use wgpu::{util::DeviceExt, *};

#[path = "raster.rs"]
mod raster;
use raster::{Asset, Draw, Raster};

const TRACE: &str = include_str!("trace.wgsl");
const DENOISE: &str = include_str!("denoise.wgsl");
const DISPLAY: &str = include_str!("display.wgsl");
const TEXT: &str = include_str!("../../src/proteinmotion/shaders/text.wgsl");
const PANEL: &str = include_str!("../../src/proteinmotion/shaders/panel.wgsl");
const NV12: &str = include_str!("../../src/proteinmotion/shaders/nv12.wgsl");
const FORMAT: TextureFormat = TextureFormat::Rgba8Unorm;

fn error(reason: impl std::fmt::Display) -> PyErr {
    PyRuntimeError::new_err(reason.to_string())
}

fn buffer(device: &Device, data: &[u8], usage: BufferUsages) -> Buffer {
    device.create_buffer_init(&util::BufferInitDescriptor {
        label: None,
        contents: if data.is_empty() { &[0; 16] } else { data },
        usage,
    })
}

fn bind(device: &Device, layout: BindGroupLayout, resources: &[BindingResource]) -> BindGroup {
    let entries: Vec<_> = resources
        .iter()
        .enumerate()
        .map(|(i, r)| BindGroupEntry {
            binding: i as u32,
            resource: r.clone(),
        })
        .collect();
    device.create_bind_group(&BindGroupDescriptor {
        label: None,
        layout: &layout,
        entries: &entries,
    })
}

fn compute(device: &Device, source: &'static str) -> ComputePipeline {
    let module = device.create_shader_module(ShaderModuleDescriptor {
        label: None,
        source: ShaderSource::Wgsl(source.into()),
    });
    device.create_compute_pipeline(&ComputePipelineDescriptor {
        label: None,
        layout: None,
        module: &module,
        entry_point: None,
        compilation_options: Default::default(),
        cache: None,
    })
}

fn graphics(
    device: &Device,
    source: &str,
    prefix: &str,
    attrs: &[VertexAttribute],
    stride: u64,
) -> RenderPipeline {
    let module = device.create_shader_module(ShaderModuleDescriptor {
        label: None,
        source: ShaderSource::Wgsl(source.into()),
    });
    let layouts = [VertexBufferLayout {
        array_stride: stride,
        step_mode: VertexStepMode::Vertex,
        attributes: attrs,
    }];
    device.create_render_pipeline(&RenderPipelineDescriptor {
        label: None,
        layout: None,
        cache: None,
        multiview_mask: None,
        depth_stencil: None,
        primitive: Default::default(),
        multisample: MultisampleState {
            count: 4,
            ..Default::default()
        },
        vertex: VertexState {
            module: &module,
            entry_point: Some(&format!("{prefix}vertex")),
            compilation_options: Default::default(),
            buffers: if attrs.is_empty() { &[] } else { &layouts },
        },
        fragment: Some(FragmentState {
            module: &module,
            entry_point: Some(&format!("{prefix}fragment")),
            compilation_options: Default::default(),
            targets: &[Some(ColorTargetState {
                format: FORMAT,
                blend: Some(BlendState::ALPHA_BLENDING),
                write_mask: ColorWrites::ALL,
            })],
        }),
    })
}

struct Accel {
    geometry: Geometry,
    bounds: [Vec3; 2],
    blas: Blas,
}

impl Accel {
    fn build(d: &Device, encoder: &mut CommandEncoder, geometry: Geometry) -> Self {
        let size = BlasTriangleGeometrySizeDescriptor {
            vertex_format: VertexFormat::Float32x3,
            vertex_count: geometry.points.len() as u32,
            index_format: Some(IndexFormat::Uint32),
            index_count: Some(geometry.triangles.len() as u32 * 3),
            flags: AccelerationStructureGeometryFlags::OPAQUE,
        };
        let blas = d.create_blas(
            &CreateBlasDescriptor {
                label: None,
                flags: AccelerationStructureFlags::PREFER_FAST_TRACE,
                update_mode: AccelerationStructureUpdateMode::Build,
            },
            BlasGeometrySizeDescriptors::Triangles {
                descriptors: vec![size.clone()],
            },
        );
        let points = buffer(d, cast_slice(&geometry.points), BufferUsages::BLAS_INPUT);
        let indices = buffer(d, cast_slice(&geometry.triangles), BufferUsages::BLAS_INPUT);
        let triangles = BlasTriangleGeometry {
            size: &size,
            vertex_buffer: &points,
            first_vertex: 0,
            vertex_stride: 12,
            index_buffer: Some(&indices),
            first_index: Some(0),
            transform_buffer: None,
            transform_buffer_offset: None,
        };
        encoder.build_acceleration_structures(
            [&BlasBuildEntry {
                blas: &blas,
                geometry: BlasGeometries::TriangleGeometries(vec![triangles]),
            }],
            [],
        );
        let mut bounds = [Vec3::splat(f32::MAX), Vec3::splat(f32::MIN)];
        for &p in &geometry.points {
            bounds[0] = bounds[0].min(p);
            bounds[1] = bounds[1].max(p);
        }
        Self {
            geometry,
            bounds,
            blas,
        }
    }
}

/// Conservative screen bounds for the entire lens, expanded by one pixel for jitter.
/// A corner behind the eye makes perspective division unsafe, so use the full image.
fn projected_bounds(frame: &Frame, accel: &[Accel], camera: &[f32; 48]) -> [f32; 4] {
    let size = Vec2::from_slice(camera);
    let eye = Vec3::from_slice(&camera[4..]);
    let forward = Vec3::from_slice(&camera[8..]);
    let right = Vec3::from_slice(&camera[12..]);
    let up = Vec3::from_slice(&camera[16..]);
    let scale = size.y / (2. * camera[7]);
    let mut lo = size;
    let mut hi = Vec2::ZERO;
    for item in &frame.instances {
        let model = crate::geometry::model(item.transform);
        let b = accel[item.geometry].bounds;
        for i in 0..8 {
            let corner = Vec3::new(b[i & 1].x, b[(i >> 1) & 1].y, b[i >> 2].z);
            let p = model.transform_point3(corner) - eye;
            let depth = p.dot(forward);
            if depth < 0.001 {
                return [0., 0., size.x, size.y];
            }
            let center = size * 0.5 + Vec2::new(p.dot(right), -p.dot(up)) * scale / depth;
            let blur = scale * camera[15] * (depth.recip() - camera[11].recip()).abs() + 1.;
            lo = lo.min(center - blur);
            hi = hi.max(center + blur);
        }
    }
    [lo.x, lo.y, hi.x, hi.y]
}

struct Readback {
    buffer: Buffer,
    submission: SubmissionIndex,
    ready: std::sync::Mutex<mpsc::Receiver<Result<(), BufferAsyncError>>>,
}

#[pyclass]
pub struct Engine {
    #[pyo3(get)]
    name: String,
    #[pyo3(get)]
    backend: String,
    device: Device,
    queue: Queue,
    pipelines: [RenderPipeline; 3],
    cinematic: Option<Cinematic>,
    raster: Option<Raster>,
    convert: Option<(ComputePipeline, Buffer)>,
    size: Extent3d,
    color: Texture,
    multisample: TextureView,
    pending: VecDeque<Readback>,
    pool: Vec<Buffer>,
    #[pyo3(get)]
    mesh_builds: u64,
}

struct Cinematic {
    trace: ComputePipeline,
    display: RenderPipeline,
    film: Buffer,
    scratch: Buffer,
    guides: Buffer,
    denoise: ComputePipeline,
    accel: Vec<Accel>,
}

fn select(backend: &str, adapter: &str, ray: bool) -> PyResult<Adapter> {
    let backends = match backend.to_lowercase().as_str() {
        "auto" | "" => Backends::METAL | Backends::VULKAN,
        "metal" => Backends::METAL,
        "vulkan" => Backends::VULKAN,
        _ => return Err(error("Rendering requires Metal or Vulkan")),
    };
    // Repeatedly loading and unloading the Vulkan ICD can make the adapter
    // disappear mid-batch on NVIDIA. Keep the loader alive across movies.
    // Enumerate fresh adapters so each device request owns its adapter.
    static INSTANCE: std::sync::OnceLock<Instance> = std::sync::OnceLock::new();
    let instance = INSTANCE.get_or_init(|| {
        Instance::new(InstanceDescriptor {
            backends: Backends::METAL | Backends::VULKAN,
            ..InstanceDescriptor::new_without_display_handle()
        })
    });
    let feature = Features::EXPERIMENTAL_RAY_QUERY;
    let name = adapter.to_lowercase();
    let candidates = block_on(instance.enumerate_adapters(backends));
    let matched = candidates.into_iter().filter(|gpu| {
        let info = gpu.get_info();
        info.device_type != DeviceType::Cpu
            && (!ray || gpu.features().contains(feature))
            && info.name.to_lowercase().contains(&name)
    });
    matched
        .min_by_key(|gpu| gpu.get_info().device_type != DeviceType::DiscreteGpu)
        .ok_or_else(|| {
            error(format!(
                "No matching Metal or Vulkan GPU for {backend} '{adapter}'. {}",
                if ray {
                    "Cinematic needs ray queries. Try --mode base."
                } else {
                    "Check the GPU driver or try --renderer native."
                }
            ))
        })
}

#[pyfunction]
#[pyo3(signature=(backend,adapter,ray=true))]
pub fn probe(backend: &str, adapter: &str, ray: bool) -> Option<String> {
    select(backend, adapter, ray)
        .ok()
        .map(|g| g.get_info().name)
}

#[pymethods]
impl Engine {
    #[new]
    #[pyo3(signature=(width,height,nv12,backend,adapter,raster=None))]
    fn new(
        width: u32,
        height: u32,
        nv12: bool,
        backend: &str,
        adapter: &str,
        raster: Option<(&str, bool, u32, u32)>,
    ) -> PyResult<Self> {
        let ray = raster.is_none();
        let gpu = select(backend, adapter, ray)?;
        let feature = if ray {
            Features::EXPERIMENTAL_RAY_QUERY
        } else {
            Features::empty()
        };
        let info = gpu.get_info();
        let limits = gpu.limits();
        let pixels = u64::from(width) * u64::from(height);
        if width == 0
            || height == 0
            || width.max(height) > limits.max_texture_dimension_2d
            || (ray && pixels * 16 > limits.max_storage_buffer_binding_size)
            || (nv12
                && u64::from(width.next_multiple_of(4)) * u64::from(height) * 3 / 2
                    > limits.max_storage_buffer_binding_size)
            || (nv12 && (!width.is_multiple_of(2) || !height.is_multiple_of(2)))
        {
            return Err(error(
                "Invalid or unsupported render dimensions (video requires even width and height)",
            ));
        }
        let (d, queue) = block_on(gpu.request_device(&DeviceDescriptor {
            required_features: feature,
            required_limits: limits,
            // wgpu gates ray queries behind this opt-in. We only submit validated,
            // indexed triangle geometry with opaque traversal and safe TLAS instances.
            experimental_features: if ray {
                unsafe { ExperimentalFeatures::enabled() }
            } else {
                ExperimentalFeatures::disabled()
            },
            ..Default::default()
        }))
        .map_err(error)?;
        let scope = d.push_error_scope(ErrorFilter::Validation);
        let size = Extent3d {
            width,
            height,
            depth_or_array_layers: 1,
        };
        let tex = |sample_count, usage| {
            d.create_texture(&TextureDescriptor {
                label: None,
                size,
                mip_level_count: 1,
                sample_count,
                dimension: TextureDimension::D2,
                format: FORMAT,
                usage,
                view_formats: &[],
            })
        };
        let color = tex(
            1,
            TextureUsages::RENDER_ATTACHMENT
                | TextureUsages::COPY_SRC
                | TextureUsages::TEXTURE_BINDING,
        );
        let multisample = tex(4, TextureUsages::RENDER_ATTACHMENT).create_view(&Default::default());
        let storage = |size| {
            d.create_buffer(&BufferDescriptor {
                label: None,
                size,
                usage: BufferUsages::STORAGE | BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            })
        };
        let convert = nv12.then(|| {
            (
                compute(&d, NV12),
                storage(u64::from(width.next_multiple_of(4)) * u64::from(height) * 3 / 2),
            )
        });
        let pipelines = [
            graphics(
                &d,
                PANEL,
                "",
                &vertex_attr_array![0=>Float32x2,1=>Float32x4],
                24,
            ),
            graphics(&d, TEXT, "stroke_", &[], 0),
            graphics(&d, TEXT, "fill_", &vertex_attr_array![0=>Float32x3], 12),
        ];
        let (cinematic, raster) = if let Some((shader, preview, msaa, scale)) = raster {
            (
                None,
                Some(Raster::new(&d, size, shader, preview, msaa, scale)?),
            )
        } else {
            let film = storage(pixels * 16);
            let scratch = storage(pixels * 16);
            let guides = storage(pixels * 8);
            let denoise = compute(&d, DENOISE);
            let trace = compute(&d, TRACE);
            let display = graphics(&d, DISPLAY, "", &[], 0);
            let mut encoder = d.create_command_encoder(&Default::default());
            let accel = primitives()
                .into_iter()
                .map(|g| Accel::build(&d, &mut encoder, g))
                .collect();
            let built = queue.submit([encoder.finish()]);
            d.poll(PollType::Wait {
                submission_index: Some(built),
                timeout: None,
            })
            .map_err(error)?;
            (
                Some(Cinematic {
                    film,
                    scratch,
                    guides,
                    trace,
                    display,
                    denoise,
                    accel,
                }),
                None,
            )
        };
        if let Some(e) = block_on(scope.pop()) {
            return Err(error(e));
        }
        Ok(Self {
            name: info.name,
            backend: format!("{:?}", info.backend),
            device: d,
            queue,
            pipelines,
            cinematic,
            raster,
            convert,
            size,

            color,
            multisample,
            pending: VecDeque::new(),
            pool: Vec::new(),
            mesh_builds: 0,
        })
    }

    // Consume the frame so no Python object can change buffers while commands are encoded.
    fn submit(
        &mut self,
        py: Python<'_>,
        mut frame: PyRefMut<'_, Frame>,
        camera: [f32; 48],
    ) -> PyResult<()> {
        if self.pending.len() >= 3 {
            return Err(error("Read a queued frame before submitting another"));
        }
        let data = std::mem::take(&mut *frame);
        py.detach(|| self.encode(data, camera))
    }

    fn asset(&self) -> PyResult<Asset> {
        let raster = self
            .raster
            .as_ref()
            .ok_or_else(|| error("Expected a raster engine"))?;
        Ok(Asset::new(self, raster))
    }

    fn rasterize(
        &mut self,
        mut frame: PyRefMut<'_, Frame>,
        camera: &[u8],
        settings: &[u8],
        draws: Vec<PyRef<'_, Draw>>,
        glow: &[u8],
    ) -> PyResult<()> {
        if self.pending.len() >= 3 {
            return Err(error("Read a queued frame before submitting another"));
        }
        let data = std::mem::take(&mut *frame);
        let scope = self.device.push_error_scope(ErrorFilter::Validation);
        let raster = self
            .raster
            .as_ref()
            .ok_or_else(|| error("Expected a raster engine"))?;
        let mut encoder = self.device.create_command_encoder(&Default::default());
        let view = self.color.create_view(&Default::default());
        raster.draw(
            self,
            &mut encoder,
            &view,
            &data,
            camera,
            settings,
            &draws,
            glow,
        )?;
        self.finish(encoder, view, scope)
    }

    fn read<'py>(&mut self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let read = self
            .pending
            .pop_front()
            .ok_or_else(|| error("No queued frame"))?;
        py.detach(|| {
            self.device
                .poll(PollType::Wait {
                    submission_index: Some(read.submission),
                    timeout: None,
                })
                .map_err(error)?;
            read.ready
                .into_inner()
                .map_err(error)?
                .recv()
                .map_err(error)?
                .map_err(error)
        })?;
        let bytes = PyBytes::new(py, &read.buffer.slice(..).get_mapped_range());
        read.buffer.unmap();
        self.pool.push(read.buffer);
        Ok(bytes)
    }
}

impl Engine {
    fn encode(&mut self, mut frame: Frame, camera: [f32; 48]) -> PyResult<()> {
        let d = &self.device;
        let path = self
            .cinematic
            .as_mut()
            .ok_or_else(|| error("Expected a cinematic engine"))?;
        let limits = d.limits();
        let max = limits.max_storage_buffer_binding_size as usize;
        if frame.instances.len() > limits.max_tlas_instance_count as usize
            || frame.attrs.len() * 16 > max
            || frame.indices.len() * 12 > max
            || frame.materials.len() * 48 > max
            || frame
                .meshes
                .iter()
                .any(|m| m.triangles.len() > limits.max_blas_primitive_count as usize)
        {
            return Err(error(
                "Geometry exceeds this GPU's acceleration or storage limits",
            ));
        }
        if !camera.iter().all(|x| x.is_finite())
            || camera[0] != self.size.width as f32
            || camera[1] != self.size.height as f32
            || !(1.0..=4096.).contains(&camera[2])
            || !(0.0..=8.).contains(&camera[3])
        {
            return Err(error("Invalid camera or sampling parameters"));
        }
        let scope = d.push_error_scope(ErrorFilter::Validation);
        let mut encoder = d.create_command_encoder(&Default::default());
        // Preserve local-space BLAS through camera moves, recoloring, rigid motion
        // and fades. Compare actual arrays so a timeline seek cannot reuse a stale mesh.
        let builds = self.mesh_builds;
        path.accel.truncate(2 + frame.meshes.len());
        for (i, mesh) in frame.meshes.drain(..).enumerate() {
            if path.accel.get(i + 2).is_some_and(|a| a.geometry == mesh) {
                continue;
            }
            let accel = Accel::build(d, &mut encoder, mesh);
            if i + 2 == path.accel.len() {
                path.accel.push(accel)
            } else {
                path.accel[i + 2] = accel
            }
            self.mesh_builds += 1;
        }
        // Finish bottom-level builds in their own command buffer. On Metal the
        // instance builder otherwise sees the previous bounds for one frame.
        if builds != self.mesh_builds {
            let built = self.queue.submit([encoder.finish()]);
            d.poll(PollType::Wait {
                submission_index: Some(built),
                timeout: None,
            })
            .map_err(error)?;
            encoder = d.create_command_encoder(&Default::default());
        }
        let mut tlas = d.create_tlas(&CreateTlasDescriptor {
            label: None,
            max_instances: frame.instances.len().max(1) as u32,
            flags: AccelerationStructureFlags::PREFER_FAST_TRACE,
            update_mode: AccelerationStructureUpdateMode::Build,
        });
        for (i, item) in frame.instances.iter().enumerate() {
            tlas[i] = Some(TlasInstance::new(
                &path.accel[item.geometry].blas,
                item.transform,
                0,
                255,
            ));
        }
        if frame.instances.is_empty() {
            // A zero mask keeps empty and annotation-only scenes valid on Metal.
            tlas[0] = Some(TlasInstance::new(
                &path.accel[0].blas,
                [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.],
                0,
                0,
            ));
            frame.materials.push(Default::default());
        }
        encoder.build_acceleration_structures([], [&tlas]);
        let mut uniforms = [0f32; 52];
        uniforms[..48].copy_from_slice(&camera);
        uniforms[48..].copy_from_slice(&projected_bounds(&frame, &path.accel, &camera));
        let params = buffer(d, cast_slice(&uniforms), BufferUsages::UNIFORM);
        let storage = |data| buffer(d, data, BufferUsages::STORAGE);
        let materials = storage(cast_slice(&frame.materials));
        let attrs = storage(cast_slice(&frame.attrs));
        let indices = storage(cast_slice(&frame.indices));
        let alpha = storage(cast_slice(&frame.alpha));
        let (w, h) = (self.size.width, self.size.height);
        // Bound work per dispatch for large stills. Each batch adds to the
        // same linear-light film, with distinct path seeds and lens samples.
        for first in (0..camera[2] as u32).step_by(32) {
            uniforms[43] = first as f32;
            let batch = if first == 0 {
                params.clone()
            } else {
                buffer(d, cast_slice(&uniforms), BufferUsages::UNIFORM)
            };
            let group = bind(
                d,
                path.trace.get_bind_group_layout(0),
                &[
                    batch.as_entire_binding(),
                    tlas.as_binding(),
                    materials.as_entire_binding(),
                    attrs.as_entire_binding(),
                    indices.as_entire_binding(),
                    alpha.as_entire_binding(),
                    path.film.as_entire_binding(),
                    path.guides.as_entire_binding(),
                ],
            );
            let mut pass = encoder.begin_compute_pass(&Default::default());
            pass.set_pipeline(&path.trace);
            pass.set_bind_group(0, &group, &[]);
            pass.dispatch_workgroups(w.div_ceil(8), h.div_ceil(8), 1);
        }
        let mut source = &path.film;
        let mut dest = &path.scratch;
        if camera[27] > 0. {
            let steps: &[u32] = if camera[15] > 0. && camera[2] > 4. {
                &[1, 2, 4]
            } else {
                &[1]
            };
            for &step in steps {
                let config = buffer(
                    d,
                    cast_slice(&[w, h, step, camera[2] as u32]),
                    BufferUsages::UNIFORM,
                );
                let group = bind(
                    d,
                    path.denoise.get_bind_group_layout(0),
                    &[
                        config.as_entire_binding(),
                        source.as_entire_binding(),
                        path.guides.as_entire_binding(),
                        dest.as_entire_binding(),
                    ],
                );
                let mut pass = encoder.begin_compute_pass(&Default::default());
                pass.set_pipeline(&path.denoise);
                pass.set_bind_group(0, &group, &[]);
                pass.dispatch_workgroups(w.div_ceil(8), h.div_ceil(8), 1);
                std::mem::swap(&mut source, &mut dest);
            }
        }
        let view = self.color.create_view(&Default::default());
        {
            let group = bind(
                d,
                path.display.get_bind_group_layout(0),
                &[params.as_entire_binding(), source.as_entire_binding()],
            );
            let mut pass = encoder.begin_render_pass(&RenderPassDescriptor {
                color_attachments: &[Some(RenderPassColorAttachment {
                    view: &self.multisample,
                    resolve_target: Some(&view),
                    depth_slice: None,
                    ops: Operations {
                        load: LoadOp::Clear(Color::BLACK),
                        store: StoreOp::Discard,
                    },
                })],
                ..Default::default()
            });
            pass.set_pipeline(&path.display);
            pass.set_bind_group(0, &group, &[]);
            pass.draw(0..3, 0..1);
            for overlay in &frame.overlays {
                self.overlay(&mut pass, overlay);
            }
        }
        self.finish(encoder, view, scope)
    }

    fn finish(
        &mut self,
        mut encoder: CommandEncoder,
        view: TextureView,
        scope: ErrorScopeGuard,
    ) -> PyResult<()> {
        let d = &self.device;
        let (w, h) = (self.size.width, self.size.height);
        let stride = (4 * w).next_multiple_of(256);
        let size = self
            .convert
            .as_ref()
            .map_or(u64::from(stride) * u64::from(h), |(_, buf)| buf.size());
        let target = self.pool.pop().unwrap_or_else(|| {
            d.create_buffer(&BufferDescriptor {
                label: None,
                size,
                usage: BufferUsages::MAP_READ | BufferUsages::COPY_DST,
                mapped_at_creation: false,
            })
        });
        if let Some((pipeline, dst)) = &self.convert {
            let group = bind(
                d,
                pipeline.get_bind_group_layout(0),
                &[BindingResource::TextureView(&view), dst.as_entire_binding()],
            );
            let mut pass = encoder.begin_compute_pass(&Default::default());
            pass.set_pipeline(pipeline);
            pass.set_bind_group(0, &group, &[]);
            pass.dispatch_workgroups(w.div_ceil(32), h.div_ceil(16), 1);
            drop(pass);
            encoder.copy_buffer_to_buffer(dst, 0, &target, 0, size);
        } else {
            encoder.copy_texture_to_buffer(
                self.color.as_image_copy(),
                TexelCopyBufferInfo {
                    buffer: &target,
                    layout: TexelCopyBufferLayout {
                        offset: 0,
                        bytes_per_row: Some(stride),
                        rows_per_image: None,
                    },
                },
                self.size,
            );
        }
        let submission = self.queue.submit([encoder.finish()]);
        if let Some(e) = block_on(scope.pop()) {
            return Err(error(e));
        }
        let (tx, ready) = mpsc::channel();
        target.slice(..).map_async(MapMode::Read, move |result| {
            let _ = tx.send(result);
        });
        self.pending.push_back(Readback {
            buffer: target,
            submission,
            ready: std::sync::Mutex::new(ready),
        });
        Ok(())
    }

    fn overlay(&self, pass: &mut RenderPass, draw: &Overlay) {
        let d = &self.device;
        let pipeline = &self.pipelines[draw.kind as usize];
        let uniform = buffer(d, &draw.uniform, BufferUsages::UNIFORM);
        let data = buffer(
            d,
            &draw.data,
            if draw.kind == 1 {
                BufferUsages::STORAGE
            } else {
                BufferUsages::VERTEX
            },
        );
        let mut resources = vec![uniform.as_entire_binding()];
        if draw.kind == 1 {
            resources.push(data.as_entire_binding());
        }
        let group = bind(d, pipeline.get_bind_group_layout(0), &resources);
        pass.set_pipeline(pipeline);
        pass.set_bind_group(0, &group, &[]);
        let n = draw.data.len() as u32;
        if draw.kind == 1 {
            pass.draw(0..6, 0..n / 32)
        } else {
            pass.set_vertex_buffer(0, data.slice(..));
            pass.draw(0..n / if draw.kind == 0 { 24 } else { 12 }, 0..1);
        }
    }
}

#[test]
fn validate_shaders() {
    for source in [TRACE, DENOISE, DISPLAY, NV12, PANEL, TEXT] {
        let shader = naga::front::wgsl::parse_str(source)
            .unwrap_or_else(|e| panic!("{}", e.emit_to_string(source)));
        naga::valid::Validator::new(
            naga::valid::ValidationFlags::all(),
            naga::valid::Capabilities::all(),
        )
        .validate(&shader)
        .unwrap_or_else(|e| panic!("{}", e.emit_to_string(source)));
    }
}
