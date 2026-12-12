//! Optional density isosurfaces. An atom update dispatches two compute kernels.
//! Orbiting the molecule reuses both 3D textures and the ray-march bind group.
use super::*;
use std::sync::Arc;

const SPLAT: &str = include_str!("../../src/proteinmotion/shaders/studio_splat.wgsl");

pub(super) struct GridPipelines {
    pub layout: BindGroupLayout,
    compute: OnceLock<[ComputePipeline; 2]>,
}

impl GridPipelines {
    pub fn new(d: &Device) -> Arc<Self> {
        let sample = BindingType::Texture {
            sample_type: TextureSampleType::Float { filterable: true },
            view_dimension: TextureViewDimension::D3,
            multisampled: false,
        };
        let uniform = BindingType::Buffer {
            ty: BufferBindingType::Uniform,
            has_dynamic_offset: false,
            min_binding_size: None,
        };
        let entries: Vec<_> = [
            uniform,
            sample,
            sample,
            BindingType::Sampler(SamplerBindingType::Filtering),
        ]
        .into_iter()
        .enumerate()
        .map(|(i, ty)| BindGroupLayoutEntry {
            binding: i as u32,
            visibility: ShaderStages::FRAGMENT,
            ty,
            count: None,
        })
        .collect();
        let layout = d.create_bind_group_layout(&BindGroupLayoutDescriptor {
            label: Some("grid"),
            entries: &entries,
        });
        Arc::new(Self {
            layout,
            compute: OnceLock::new(),
        })
    }

    fn kernels(&self, d: &Device) -> &[ComputePipeline; 2] {
        self.compute.get_or_init(|| {
            let module = d.create_shader_module(ShaderModuleDescriptor {
                label: Some("splat"),
                source: ShaderSource::Wgsl(SPLAT.into()),
            });
            ["splat_atoms", "resolve_grid"].map(|name| {
                d.create_compute_pipeline(&ComputePipelineDescriptor {
                    label: Some(name),
                    layout: None,
                    module: &module,
                    entry_point: Some(name),
                    compilation_options: Default::default(),
                    cache: None,
                })
            })
        })
    }
}

pub(super) struct Grid {
    dims: [u32; 3],
    uniform: Buffer,
    group: BindGroup,
    accum: Buffer,
    density: TextureView,
    color: TextureView,
}

impl Grid {
    fn new(d: &Device, pipes: &GridPipelines, dims: [u32; 3]) -> PyResult<Self> {
        let [width, height, depth_or_array_layers] = dims;
        let limits = d.limits();
        if dims
            .iter()
            .any(|&n| n == 0 || n > limits.max_texture_dimension_3d)
        {
            return Err(error("Density grid exceeds device dimensions"));
        }
        let bytes = dims.iter().fold(20u64, |n, &dim| n * u64::from(dim));
        if bytes > limits.max_storage_buffer_binding_size {
            return Err(error("Reduce StudioLook.surface_voxels to fit this device"));
        }
        let accum = d.create_buffer(&BufferDescriptor {
            label: None,
            size: bytes,
            usage: BufferUsages::STORAGE | BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let texture = || {
            d.create_texture(&TextureDescriptor {
                label: None,
                size: Extent3d {
                    width,
                    height,
                    depth_or_array_layers,
                },
                mip_level_count: 1,
                sample_count: 1,
                dimension: TextureDimension::D3,
                format: HDR,
                usage: TextureUsages::STORAGE_BINDING | TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            })
            .create_view(&Default::default())
        };
        let (density, color) = (texture(), texture());
        let sampler = d.create_sampler(&SamplerDescriptor {
            mag_filter: FilterMode::Linear,
            min_filter: FilterMode::Linear,
            ..Default::default()
        });
        let uniform = buffer(d, &[0; 240], BufferUsages::UNIFORM | BufferUsages::COPY_DST);
        let group = bind(
            d,
            pipes.layout.clone(),
            &[
                uniform.as_entire_binding(),
                BindingResource::TextureView(&density),
                BindingResource::TextureView(&color),
                BindingResource::Sampler(&sampler),
            ],
        );
        Ok(Self {
            dims,
            uniform,
            group,
            accum,
            density,
            color,
        })
    }

    fn update(
        &self,
        d: &Device,
        queue: &Queue,
        pipes: &GridPipelines,
        inputs: (&[u8], &[u8], &[u8]),
    ) -> PyResult<()> {
        let (params, atoms, colors) = inputs;
        let words = rows::<u32>(params)?;
        if words.len() != 12
            || words[4..7] != self.dims
            || words[7] == 0
            || atoms.len() != words[7] as usize * 16
            || atoms.len() != colors.len()
            || atoms.len() as u64 > d.limits().max_storage_buffer_binding_size
            || words[7].div_ceil(64) > d.limits().max_compute_workgroups_per_dimension
        {
            return Err(error("Invalid density inputs"));
        }
        let [splat, resolve] = pipes.kernels(d);
        let params = buffer(d, params, BufferUsages::UNIFORM);
        let atoms = buffer(d, atoms, BufferUsages::STORAGE);
        let colors = buffer(d, colors, BufferUsages::STORAGE);
        let first = bind(
            d,
            splat.get_bind_group_layout(0),
            &[
                params.as_entire_binding(),
                atoms.as_entire_binding(),
                colors.as_entire_binding(),
                self.accum.as_entire_binding(),
            ],
        );
        // resolve_grid uses bindings 0 and 3-5 from the same WGSL module.
        let entries = [
            (0, params.as_entire_binding()),
            (3, self.accum.as_entire_binding()),
            (4, BindingResource::TextureView(&self.density)),
            (5, BindingResource::TextureView(&self.color)),
        ]
        .map(|(binding, resource)| BindGroupEntry { binding, resource });
        let second = d.create_bind_group(&BindGroupDescriptor {
            label: None,
            layout: &resolve.get_bind_group_layout(0),
            entries: &entries,
        });
        let mut encoder = d.create_command_encoder(&Default::default());
        encoder.clear_buffer(&self.accum, 0, None);
        let mut pass = encoder.begin_compute_pass(&Default::default());
        pass.set_pipeline(splat);
        pass.set_bind_group(0, &first, &[]);
        pass.dispatch_workgroups(words[7].div_ceil(64), 1, 1);
        pass.set_pipeline(resolve);
        pass.set_bind_group(0, &second, &[]);
        let [x, y, z] = self.dims.map(|n| n.div_ceil(4));
        pass.dispatch_workgroups(x, y, z);
        drop(pass);
        queue.submit([encoder.finish()]);
        Ok(())
    }
}

impl Asset {
    pub(super) fn draw_grid(
        &mut self,
        params: &[u8],
        inputs: Option<(&[u8], &[u8], &[u8])>,
        transparent: bool,
    ) -> PyResult<Draw> {
        let d = &self.device;
        if params.len() != 240 {
            return Err(error("Invalid grid uniform"));
        }
        let values = rows::<f32>(params)?;
        let dims = [values[52] as u32, values[53] as u32, values[54] as u32];
        let scope = d.push_error_scope(ErrorFilter::Validation);
        if self.grid.as_ref().is_none_or(|g| g.dims != dims) {
            if inputs.is_none() {
                return Err(error("New grid requires atom positions and colors"));
            }
            self.grid = Some(Grid::new(d, &self.field, dims)?);
        }
        let grid = self.grid.as_ref().unwrap();
        if let Some(inputs) = inputs {
            grid.update(d, &self.queue, &self.field, inputs)?;
            self.uploads += 1;
        }
        self.queue.write_buffer(&grid.uniform, 0, params);
        if let Some(e) = block_on(scope.pop()) {
            return Err(error(e));
        }
        Ok(Draw {
            device: d.clone(),
            group: grid.group.clone(),
            mesh: None,
            kind: Kind::Grid,
            instances: 1,
            transparent,
        })
    }
}
