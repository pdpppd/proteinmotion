//! Geometry stays in local Å. Only transforms change during a rigid rotation.
//! Spheres and cylinders share two acceleration structures across the whole movie.
use bytemuck::{Pod, Zeroable};
use glam::{Mat4, Vec3, Vec4};
use pyo3::{exceptions::PyValueError, prelude::*};

pub type Transform = [f32; 12];

pub fn rows<T: Pod>(bytes: &[u8]) -> PyResult<&[T]> {
    bytemuck::try_cast_slice(bytes)
        .map_err(|_| PyValueError::new_err("Invalid packed geometry buffer length or alignment"))
}

fn check(valid: bool) -> PyResult<()> {
    if valid {
        Ok(())
    } else {
        Err(PyValueError::new_err(
            "Invalid molecular geometry or array shape",
        ))
    }
}

#[derive(Default, PartialEq)]
pub struct Geometry {
    pub points: Vec<Vec3>,
    pub triangles: Vec<[u32; 3]>,
}

#[repr(C)]
#[derive(Copy, Clone, Pod, Zeroable)]
pub struct Attribute {
    normal: Vec3,
    color: u32,
}

fn pack(rgb: Vec3) -> u32 {
    let [r, g, b] = (rgb.clamp(Vec3::ZERO, Vec3::ONE) * 255.0)
        .round()
        .as_uvec3()
        .to_array();
    r | (g << 8) | (b << 16)
}

#[repr(C)]
#[derive(Copy, Clone, Default, Pod, Zeroable)]
pub struct Material {
    // Kind, first attribute, first face, flags (1 = tight cutaway, 2 = unlit, 4 = tunnel).
    pub meta: [u32; 4],
    pub start: Vec4,
    pub end: Vec4,
}

pub struct Instance {
    pub geometry: usize,
    pub transform: Transform,
}

#[pyclass]
#[derive(Default)]
pub struct Frame {
    pub meshes: Vec<Geometry>,
    pub instances: Vec<Instance>,
    pub materials: Vec<Material>,
    pub attrs: Vec<Attribute>,
    pub indices: Vec<[u32; 3]>,
    pub alpha: Vec<f32>,
    pub overlays: Vec<Overlay>,
}

pub struct Overlay {
    pub kind: u32,
    pub uniform: Vec<u8>,
    pub data: Vec<u8>,
}

// Sweep two consecutive circular rings. The final quad wraps to the first vertex.
fn strip(tris: &mut Vec<[u32; 3]>, base: u32, sides: u32) {
    for j in 0..sides {
        let a = base + j;
        let b = base + (j + 1) % sides;
        tris.extend([[a, b, b + sides], [a, b + sides, a + sides]]);
    }
}

fn circle(sides: u32) -> Vec<(f32, f32)> {
    (0..sides)
        .map(|j| (std::f32::consts::TAU * j as f32 / sides as f32).sin_cos())
        .collect()
}

pub fn primitives() -> [Geometry; 2] {
    let mut sphere = Geometry::default();
    let mut cylinder = Geometry::default();
    let sides = 48;
    let ring = circle(sides);
    for i in 0..=24 {
        let (r, z) = (std::f32::consts::PI * i as f32 / 24.).sin_cos();
        for &(s, c) in &ring {
            sphere.points.push(Vec3::new(c * r, s * r, z));
        }
        if i > 0 {
            strip(&mut sphere.triangles, (i - 1) * sides, sides);
        }
    }
    for z in [0., 1.] {
        for &(s, c) in &ring {
            cylinder.points.push(Vec3::new(c, s, z));
        }
    }
    strip(&mut cylinder.triangles, 0, sides);
    [sphere, cylinder]
}

pub fn model(t: Transform) -> Mat4 {
    Mat4::from_cols_array(&[
        t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7], t[8], t[9], t[10], t[11], 0., 0., 0., 1.,
    ])
    .transpose()
}

fn smooth(lo: f32, hi: f32, x: f32) -> f32 {
    let t = ((x - lo) / (hi - lo)).clamp(0., 1.);
    t * t * (3. - 2. * t)
}

impl Frame {
    fn instance(&mut self, geometry: usize, transform: Transform, material: Material) {
        self.instances.push(Instance {
            geometry,
            transform,
        });
        self.materials.push(material);
    }

    fn primitive(&mut self, kind: u32, transform: Mat4, start: Vec4, end: Vec4) {
        let t = transform.transpose().to_cols_array()[..12]
            .try_into()
            .unwrap();
        self.instance(
            if kind == 2 { 1 } else { 0 },
            t,
            Material {
                meta: [kind, 0, 0, 0],
                start,
                end,
            },
        );
    }

    fn add_mesh(&mut self, transform: Transform, mesh: Geometry, flags: u32) -> PyResult<()> {
        check(
            mesh.points.iter().all(|p| p.is_finite()) && transform.iter().all(|x| x.is_finite()),
        )?;
        let first = self.attrs.len() - mesh.points.len();
        // StructureMorph can place the hidden and visible backbones at exactly
        // the same depth. Advancing past an invisible hit would skip both.
        let first_face = self.indices.len();
        if self.alpha[first_face..].iter().all(|&a| a <= 0.) {
            self.attrs.truncate(first);
            self.alpha.truncate(first_face);
            return Ok(());
        }
        let meta = [0, first as u32, self.indices.len() as u32, flags];
        self.indices.extend_from_slice(&mesh.triangles);
        self.instance(
            self.meshes.len() + 2,
            transform,
            Material {
                meta,
                ..Default::default()
            },
        );
        self.meshes.push(mesh);
        Ok(())
    }

    fn vertex(&mut self, mesh: &mut Geometry, p: Vec3, n: Vec3, rgb: Vec3) {
        mesh.points.push(p);
        self.attrs.push(Attribute {
            normal: n,
            color: pack(rgb),
        });
    }
}

#[pymethods]
impl Frame {
    #[new]
    fn new() -> Self {
        Self::default()
    }

    fn overlay(&mut self, kind: u32, uniform: &[u8], data: &[u8]) -> PyResult<()> {
        let (size, stride) = match kind {
            0 => (16, 72),
            1 => (64, 32),
            2 => (64, 36),
            _ => return Err(PyValueError::new_err("Unknown overlay type")),
        };
        check(uniform.len() == size && data.len().is_multiple_of(stride))?;
        if !data.is_empty() {
            self.overlays.push(Overlay {
                kind,
                uniform: uniform.to_vec(),
                data: data.to_vec(),
            });
        }
        Ok(())
    }

    // Explicit triangles for bases, slices and maps.
    fn mesh(
        &mut self,
        transform: Transform,
        vertices: &[u8],
        faces: &[u8],
        opacity: &[u8],
        flags: u32,
    ) -> PyResult<()> {
        let v = rows::<[f32; 9]>(vertices)?;
        let f = rows::<[u32; 3]>(faces)?;
        let a = rows::<f32>(opacity)?;
        check(f.len() == a.len() && f.iter().flatten().all(|&i| (i as usize) < v.len()))?;
        if f.is_empty() {
            return Ok(());
        }
        let mut mesh = Geometry {
            points: Vec::with_capacity(v.len()),
            triangles: f.to_vec(),
        };
        for row in v {
            self.vertex(
                &mut mesh,
                Vec3::from_slice(row),
                Vec3::from_slice(&row[3..]),
                Vec3::from_slice(&row[6..]),
            );
        }
        self.alpha.extend_from_slice(a);
        self.add_mesh(transform, mesh, flags)
    }

    // Skin a reference isosurface on its four nearest atoms. Accumulate area-weighted
    // normals on the displaced mesh, including across changes in conformation.
    fn surface(
        &mut self,
        transform: Transform,
        reference: &[u8],
        neighbors: &[u8],
        weights: &[u8],
        faces: &[u8],
        atoms: &[u8],
    ) -> PyResult<()> {
        let v = rows::<Vec3>(reference)?;
        let ids = rows::<[u32; 4]>(neighbors)?;
        let w = rows::<[f32; 4]>(weights)?;
        let f = rows::<[u32; 3]>(faces)?;
        let a = rows::<[f32; 7]>(atoms)?;
        check(
            v.len() == ids.len()
                && v.len() == w.len()
                && ids.iter().flatten().all(|&i| (i as usize) < a.len())
                && f.iter().flatten().all(|&i| (i as usize) < v.len()),
        )?;
        if f.is_empty() {
            return Ok(());
        }
        let mut mesh = Geometry {
            points: Vec::with_capacity(v.len()),
            triangles: f.to_vec(),
        };
        let base = self.attrs.len();
        for ((p, indices), weight) in v.iter().zip(ids).zip(w) {
            let mut xyz = *p;
            for (&index, &k) in indices.iter().zip(weight) {
                xyz += Vec3::from_slice(&a[index as usize]) * k;
            }
            self.vertex(
                &mut mesh,
                xyz,
                Vec3::ZERO,
                Vec3::from_slice(&a[indices[0] as usize][3..]),
            );
        }
        for tri in f {
            let [x, y, z] = tri.map(|i| mesh.points[i as usize]);
            let n = (y - x).cross(z - x);
            let mut alpha = 1.0f32;
            for &i in tri {
                self.attrs[base + i as usize].normal += n;
                alpha = alpha.min(a[ids[i as usize][0] as usize][6]);
            }
            self.alpha.push(alpha);
        }
        for attr in &mut self.attrs[base..] {
            attr.normal = attr.normal.normalize_or_zero();
        }
        self.add_mesh(transform, mesh, 1)
    }

    // xyz, radius, display RGB, opacity. Bond ends meet the sphere surfaces
    // exactly even when the spheres or the molecule are translucent.
    fn atoms(
        &mut self,
        transform: Transform,
        atoms: &[u8],
        bonds: &[u8],
        radius: f32,
        spheres: bool,
    ) -> PyResult<()> {
        let atoms = rows::<[f32; 8]>(atoms)?;
        let bonds = rows::<[u32; 2]>(bonds)?;
        check(
            transform.iter().all(|x| x.is_finite())
                && atoms.iter().flatten().all(|v| v.is_finite())
                && bonds.iter().flatten().all(|&i| (i as usize) < atoms.len()),
        )?;
        let m = model(transform);
        if spheres {
            for a in atoms {
                if a[7] <= 0. || a[3] <= 0. {
                    continue;
                }
                let local = Mat4::from_translation(Vec3::from_slice(a))
                    * Mat4::from_scale(Vec3::splat(a[3]));
                self.primitive(1, m * local, Vec4::from_slice(&a[4..]), Vec4::ZERO);
            }
        }
        for &[i, j] in bonds {
            let (a, b) = (&atoms[i as usize], &atoms[j as usize]);
            let opacity = a[7].min(b[7]);
            if opacity <= 0. || radius <= 0. {
                continue;
            }
            let p = Vec3::from_slice(a);
            let delta = Vec3::from_slice(b) - p;
            let length = delta.length();
            let trim = |r: f32| {
                if spheres {
                    (r * r - radius * radius).max(0.).sqrt()
                } else {
                    0.
                }
            };
            let (left, right) = (trim(a[3]), trim(b[3]));
            let span = length - left - right;
            if span <= 1e-6 {
                continue;
            }
            let dir = delta / length;
            let u = dir.any_orthonormal_vector();
            let v = dir.cross(u);
            let local = Mat4::from_cols(
                (u * radius).extend(0.),
                (v * radius).extend(0.),
                (dir * span).extend(0.),
                (p + left * dir).extend(1.),
            );
            let color = |t| {
                Vec3::from_slice(&a[4..])
                    .lerp(Vec3::from_slice(&b[4..]), t)
                    .extend(opacity)
            };
            self.primitive(
                2,
                m * local,
                color(left / length),
                color(1. - right / length),
            );
        }
        Ok(())
    }

    fn glow(&mut self, particles: &[u8]) -> PyResult<()> {
        for row in rows::<[f32; 8]>(particles)? {
            check(row.iter().all(|v| v.is_finite()))?;
            if row[6] > 0. && row[7] > 0. {
                self.primitive(
                    3,
                    Mat4::from_translation(Vec3::from_slice(row))
                        * Mat4::from_scale(Vec3::splat(row[6])),
                    Vec3::from_slice(&row[3..]).extend(row[7]),
                    Vec4::ZERO,
                );
            }
        }
        Ok(())
    }

    // Reuse the unit cylinder. The shader evaluates ring spacing in Å at each hit,
    // so tracking the camera or opening a cutaway never rebuilds the wall mesh.
    fn tunnel(&mut self, center: [f32; 3], axis: [f32; 3], params: [f32; 5]) -> PyResult<()> {
        let [floor, outer, radius, opacity, spacing] = params;
        let height = outer - floor;
        let dir = Vec3::from(axis).normalize_or_zero();
        let center = Vec3::from(center);
        check(params.iter().all(|x| x.is_finite()) && center.is_finite() && spacing > 0.)?;
        if height <= 1. || radius <= 0. || dir == Vec3::ZERO {
            return Ok(());
        }
        let u = dir.any_orthonormal_vector();
        let transform = Mat4::from_cols(
            (u * radius).extend(0.),
            (dir.cross(u) * radius).extend(0.),
            (dir * height).extend(0.),
            (center + dir * floor).extend(1.),
        )
        .transpose()
        .to_cols_array()[..12]
            .try_into()
            .unwrap();
        self.instance(
            1,
            transform,
            Material {
                meta: [4, 0, 0, 4],
                start: Vec4::new(height, spacing, 0., opacity),
                end: Vec4::ZERO,
            },
        );
        Ok(())
    }

    // Segment layout matches geometry.segments. The keyframe axes are constant
    // during a morph. Interpolate just the two guide atoms of each segment.
    fn cartoon(
        &mut self,
        transform: Transform,
        segments: &[u8],
        atoms: &[u8],
        guides: &[u8],
        style: [f32; 3],
    ) -> PyResult<()> {
        let segments = rows::<[f32; 20]>(segments)?;
        let atoms = rows::<[f32; 9]>(atoms)?;
        let guides = rows::<[f32; 8]>(guides)?;
        check(atoms.len() == guides.len())?;
        if segments.is_empty() {
            return Ok(());
        }
        let [cartoon, ribbon, ribbon_width] = style;
        let mix = cartoon / (cartoon + ribbon).max(1e-8);
        const STEPS: u32 = 16;
        const SIDES: u32 = 20;
        let ring = circle(SIDES);
        let mut mesh = Geometry::default();
        for row in segments {
            let ids = [0, 1, 2, 3].map(|j| row[j].to_bits() as usize);
            check(ids.iter().all(|&i| i < atoms.len()))?;
            let [a, b, c, d] = ids.map(|i| Vec3::from_slice(&atoms[i]));
            let (left, right) = (&atoms[ids[1]], &atoms[ids[2]]);
            let (first, strength, flip_a) = guide(&guides[ids[1]], left[3]);
            let (mut second, _, flip_b) = guide(&guides[ids[2]], right[3]);
            let twist = flip_a != flip_b;
            let middle = (left[3] + right[3]) * 0.5;
            if twist && middle > 0.5 {
                second = -second
            }
            let firm = strength
                * if twist {
                    smooth(0.1, 0.25, (middle - 0.5).abs())
                } else {
                    1.
                };
            let tint = |c: Vec3, v: &[f32; 9]| c * (1. - v[7]) + Vec3::from_slice(&v[4..]);
            let ca = tint(Vec3::from_slice(&row[8..]), left);
            let cb = tint(Vec3::from_slice(&row[12..]), right);
            // Cubic Catmull-Rom coefficients and analytic derivative.
            let q = (c - a) * 0.5;
            let r = (2. * a - 5. * b + 4. * c - d) * 0.5;
            let s = (-a + 3. * b - 3. * c + d) * 0.5;
            for j in 0..=STEPS {
                let t = j as f32 / STEPS as f32;
                let center = b + t * (q + t * (r + t * s));
                let tangent = (q + t * (2. * r + 3. * t * s)).normalize_or(Vec3::Z);
                let hold = row[18] * mix * (1. - smooth(0.85, 1., t));
                let along = firm * t + (1. - firm) * smooth(0.35, 0.65, t);
                let guide = first.lerp(second, along * (1. - hold));
                let flat = 1.
                    - (1. - firm)
                        * smooth(0.22, 0.36, t)
                        * smooth(0.22, 0.36, 1. - t)
                        * (1. - hold);
                let u = (guide - tangent * guide.dot(tangent))
                    .normalize_or(tangent.any_orthonormal_vector());
                let v = tangent.cross(u);
                let shape = |i: usize, base: f32| {
                    ((1. - mix) * base + mix * ((1. - t) * row[i] + t * row[i + 1])).max(1e-5)
                };
                let h = shape(6, 0.13);
                let w = h + flat * (shape(4, ribbon_width) - h);
                let mut cap = 1.;
                if row[16] > 0.5 {
                    cap *= smooth(0., 0.12, t)
                }
                if row[17] > 0.5 {
                    cap *= smooth(0., 0.12, 1. - t)
                }
                let rgb = ca.lerp(cb, t);
                let base = mesh.points.len() as u32;
                for &(sin, cos) in &ring {
                    let p = center + cap * (u * (w * cos) + v * (h * sin));
                    let n = (u * (cos / w) + v * (sin / h)).normalize_or_zero();
                    self.vertex(&mut mesh, p, n, rgb);
                }
                if j > 0 {
                    strip(&mut mesh.triangles, base - SIDES, SIDES);
                    let owner = if j <= STEPS / 2 { left } else { right };
                    self.alpha
                        .extend([owner[8] * (cartoon + ribbon); (2 * SIDES) as usize]);
                }
            }
        }
        self.add_mesh(transform, mesh, 1)
    }
}

fn guide(keyframes: &[f32; 8], t: f32) -> (Vec3, f32, bool) {
    let a = Vec3::from_slice(keyframes);
    let b = Vec3::from_slice(&keyframes[4..]);
    // The guide represents an unoriented axis. Aligning signs before blending
    // avoids pinching the ribbon when the axes are nearly antiparallel.
    let flip = a.dot(b) < 0.;
    let axis = a * (1. - t) + if flip { -b } else { b } * t;
    (axis, keyframes[3] * (1. - t) + keyframes[7] * t, flip)
}

#[cfg(test)]
mod tests {
    use super::*;

    const IDENTITY: Transform = [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.];

    #[test]
    fn antiparallel_guides_keep_cartoon_width() {
        let k = [1., 0., 0., 0.25, -1., 0., 0., 0.75];
        assert_eq!(guide(&k, 0.5), (Vec3::X, 0.5, true));
    }

    #[test]
    fn hidden_twin_preserves_visible_mesh_offsets() {
        let mut f = Frame::default();
        let vertices = [0_f32; 27];
        let face = [0_u32, 1, 2];
        for alpha in [0_f32, 1., 0., 0.5] {
            f.mesh(
                IDENTITY,
                bytemuck::bytes_of(&vertices),
                bytemuck::bytes_of(&face),
                bytemuck::bytes_of(&alpha),
                0,
            )
            .unwrap();
        }
        assert_eq!(f.instances.len(), 2);
        assert_eq!(f.attrs.len(), 6);
        assert_eq!(f.alpha, [1., 0.5]);
        assert_eq!(f.materials[1].meta, [0, 3, 1, 0]);
    }

    #[test]
    fn trimmed_bonds_meet_sphere_surfaces() {
        let atoms = [
            [0f32, 0., 0., 0.5, 1., 0., 0., 1.],
            [2., 0., 0., 0.5, 0., 1., 0., 0.5],
        ];
        let mut f = Frame::default();
        f.atoms(
            IDENTITY,
            bytemuck::bytes_of(&atoms),
            bytemuck::bytes_of(&[0u32, 1]),
            0.3,
            true,
        )
        .unwrap();
        assert_eq!(f.instances.len(), 3);
        assert_eq!(f.materials[2].start.w, 0.5);
        let m = model(f.instances[2].transform);
        assert!(
            m.transform_point3(Vec3::ZERO)
                .abs_diff_eq(Vec3::X * 0.4, 1e-5)
        );
        assert!(m.transform_point3(Vec3::Z).abs_diff_eq(Vec3::X * 1.6, 1e-5));
    }

    #[test]
    fn primitive_indices_and_scale() {
        let [sphere, cylinder] = primitives();
        for primitive in [&sphere, &cylinder] {
            assert!(
                primitive
                    .triangles
                    .iter()
                    .flatten()
                    .all(|&i| (i as usize) < primitive.points.len())
            );
        }
        assert!(sphere.points.iter().all(|p| (p.length() - 1.).abs() < 1e-5));
        assert!(
            cylinder
                .points
                .iter()
                .all(|p| (p.truncate().length() - 1.).abs() < 1e-5)
        );
    }
}
