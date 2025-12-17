# Spectral Ray Tracer in Tomo
# A physically-based ray tracer with full spectral simulation (81 wavelengths)
# Supports: reflections, refractions with dispersion, shadows, diffuse lighting

# ============================================================================
# PHASE 1: CORE DATA STRUCTURES
# ============================================================================

# ----------------------------------------------------------------------------
# Vec3: 3D Vector with all necessary operations
# ----------------------------------------------------------------------------
struct Vec3(x:Num, y:Num, z:Num)

    # Vector addition
    func add(a:Vec3, b:Vec3 -> Vec3)
        return Vec3(a.x + b.x, a.y + b.y, a.z + b.z)

    # Vector subtraction
    func sub(a:Vec3, b:Vec3 -> Vec3)
        return Vec3(a.x - b.x, a.y - b.y, a.z - b.z)

    # Scalar multiplication
    func mul(v:Vec3, s:Num -> Vec3)
        return Vec3(v.x * s, v.y * s, v.z * s)

    # Component-wise multiplication
    func mul_vec(a:Vec3, b:Vec3 -> Vec3)
        return Vec3(a.x * b.x, a.y * b.y, a.z * b.z)

    # Dot product
    func dot(a:Vec3, b:Vec3 -> Num)
        return a.x * b.x + a.y * b.y + a.z * b.z

    # Cross product
    func cross(a:Vec3, b:Vec3 -> Vec3)
        return Vec3(
            a.y * b.z - a.z * b.y,
            a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x
        )

    # Vector length
    func length(v:Vec3 -> Num)
        return (v.x * v.x + v.y * v.y + v.z * v.z).sqrt() or 0.0

    # Normalize vector to unit length
    func normalize(v:Vec3 -> Vec3)
        len := v.length()
        if len < 0.0000001
            return Vec3(0, 0, 0)
        return Vec3(v.x / len, v.y / len, v.z / len)

    # Reflect vector around normal
    func reflect(v:Vec3, n:Vec3 -> Vec3)
        return v.sub(n.mul(2.0 * v.dot(n)))

    # Refract vector through surface (Snell's law)
    # Returns none for total internal reflection
    func refract(v:Vec3, n:Vec3, eta:Num -> Vec3?)
        dt := v.dot(n)
        discriminant := 1.0 - eta * eta * (1.0 - dt * dt)
        if discriminant > 0.0
            sqrtd := discriminant.sqrt() or 0.0
            return v.mul(eta).sub(n.mul(eta * dt + sqrtd))
        else
            return none  # Total internal reflection

    # Constants
    ZERO := Vec3(0.0, 0.0, 0.0)
    ONE := Vec3(1.0, 1.0, 1.0)

# ----------------------------------------------------------------------------
# Ray: Origin and direction
# ----------------------------------------------------------------------------
struct Ray(origin:Vec3, direction:Vec3)

    # Get point along ray at parameter t
    func at(r:Ray, t:Num -> Vec3)
        return r.origin.add(r.direction.mul(t))

# ----------------------------------------------------------------------------
# Spectrum: 81 wavelength bins from 380-780nm at 5nm intervals
# ----------------------------------------------------------------------------
# Helper: indices array for spectrum operations
_SPECTRUM_INDICES := [
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10,
    11, 12, 13, 14, 15, 16, 17, 18, 19, 20,
    21, 22, 23, 24, 25, 26, 27, 28, 29, 30,
    31, 32, 33, 34, 35, 36, 37, 38, 39, 40,
    41, 42, 43, 44, 45, 46, 47, 48, 49, 50,
    51, 52, 53, 54, 55, 56, 57, 58, 59, 60,
    61, 62, 63, 64, 65, 66, 67, 68, 69, 70,
    71, 72, 73, 74, 75, 76, 77, 78, 79, 80,
    81
]

struct Spectrum(intensities:[Num])

    # Create spectrum from single intensity (gray)
    func from_value(value:Num -> Spectrum)
        return Spectrum([
            value, value, value, value, value, value, value, value, value, value,
            value, value, value, value, value, value, value, value, value, value,
            value, value, value, value, value, value, value, value, value, value,
            value, value, value, value, value, value, value, value, value, value,
            value, value, value, value, value, value, value, value, value, value,
            value, value, value, value, value, value, value, value, value, value,
            value, value, value, value, value, value, value, value, value, value,
            value, value, value, value, value, value, value, value, value, value,
            value
        ])

    # Create black spectrum (all zeros)
    func black(-> Spectrum)
        return Spectrum([
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0
        ])

    # Add two spectra
    func add(a:Spectrum, b:Spectrum -> Spectrum)
        result := @a.intensities
        for i in _SPECTRUM_INDICES
            result[i] = a.intensities[i]! + b.intensities[i]!
        return Spectrum(result[])

    # Multiply two spectra (component-wise)
    func mul(a:Spectrum, b:Spectrum -> Spectrum)
        result := @a.intensities
        for i in _SPECTRUM_INDICES
            result[i] = a.intensities[i]! * b.intensities[i]!
        return Spectrum(result[])

    # Scale spectrum by scalar
    func scale(s:Spectrum, factor:Num -> Spectrum)
        result := @s.intensities
        for i in _SPECTRUM_INDICES
            result[i] = s.intensities[i]! * factor
        return Spectrum(result[])

    # Clamp spectrum values to [0, 1]
    func clamp(s:Spectrum -> Spectrum)
        result := @s.intensities
        for i in _SPECTRUM_INDICES
            val := (s.intensities[i]! _max_ 0.0) _min_ 1.0
            result[i] = val
        return Spectrum(result[])

    # Get wavelength in nm for index (1-based)
    func wavelength_for_index(i:Int -> Num)
        return 380.0 + Num(i - 1) * 5.0

    # Get intensity at a specific index (1-based)
    func at_index(s:Spectrum, i:Int -> Num)
        return s.intensities[i]!

    # Constants
    BLACK := Spectrum.black()
    WHITE := Spectrum.from_value(1.0)

# ----------------------------------------------------------------------------
# Material: Different surface types with spectral properties
# ----------------------------------------------------------------------------
enum Material(
    Diffuse(reflectance:Spectrum),
    Metal(reflectance:Spectrum, fuzziness:Num),
    Dielectric(
        reflectance:Spectrum,
        ior_coefficients:[Num]  # Cauchy equation coefficients [A, B, C]
    ),
    Emissive(emission:Spectrum)
)

    # Get refractive index for wavelength using Cauchy's equation
    # n(λ) = A + B/λ² + C/λ⁴ where λ is in micrometers
    func ior_at_wavelength(m:Material, wavelength_nm:Num -> Num)
        when m
        is Dielectric(_, coeffs)
            wl_um := wavelength_nm / 1000.0  # Convert nm to μm
            return coeffs[1]! + coeffs[2]! / (wl_um * wl_um) + coeffs[3]! / (wl_um ^ 4.0)
        else
            return 1.0  # Air

# ----------------------------------------------------------------------------
# HitRecord: Information about ray-surface intersection
# ----------------------------------------------------------------------------
struct HitRecord(
    point:Vec3,
    normal:Vec3,
    t:Num,
    front_face:Bool,
    material:Material
)

# ----------------------------------------------------------------------------
# Shape: Geometric primitives
# ----------------------------------------------------------------------------
enum Shape(
    Sphere(center:Vec3, radius:Num, material:Material),
    Plane(point:Vec3, normal:Vec3, material:Material),
    Triangle(v0:Vec3, v1:Vec3, v2:Vec3, material:Material),
    Box(min_corner:Vec3, max_corner:Vec3, material:Material)
)

# ============================================================================
# PHASE 2: RAY-GEOMETRY INTERSECTIONS
# ============================================================================

# ----------------------------------------------------------------------------
# Sphere Intersection (Analytical)
# ----------------------------------------------------------------------------
func intersect_sphere(ray:Ray, sphere:Shape, t_min:Num, t_max:Num -> HitRecord?)
    when sphere
    is Sphere(center, radius, mat)
        oc := ray.origin.sub(center)
        a := ray.direction.dot(ray.direction)
        half_b := oc.dot(ray.direction)
        c := oc.dot(oc) - radius * radius
        discriminant := half_b * half_b - a * c

        if discriminant < 0.0
            return none

        sqrtd := discriminant.sqrt() or 0.0
        root := (-half_b - sqrtd) / a

        if root < t_min or root > t_max
            root = (-half_b + sqrtd) / a
            if root < t_min or root > t_max
                return none

        hit_point := ray.at(root)
        outward_normal := hit_point.sub(center).mul(1.0 / radius)
        front_face := ray.direction.dot(outward_normal) < 0.0
        normal := if front_face then outward_normal else outward_normal.mul(-1.0)

        return HitRecord(hit_point, normal, root, front_face, mat)
    else
        return none

# ----------------------------------------------------------------------------
# Plane Intersection
# ----------------------------------------------------------------------------
func intersect_plane(ray:Ray, plane:Shape, t_min:Num, t_max:Num -> HitRecord?)
    when plane
    is Plane(point, normal, mat)
        denom := normal.dot(ray.direction)

        # Parallel to plane
        if denom.abs() < 0.0001
            return none

        t := point.sub(ray.origin).dot(normal) / denom

        if t < t_min or t > t_max
            return none

        hit_point := ray.at(t)
        front_face := denom < 0.0
        face_normal := if front_face then normal else normal.mul(-1.0)

        return HitRecord(hit_point, face_normal, t, front_face, mat)
    else
        return none

# ----------------------------------------------------------------------------
# Triangle Intersection (Möller-Trumbore)
# ----------------------------------------------------------------------------
func intersect_triangle(ray:Ray, tri:Shape, t_min:Num, t_max:Num -> HitRecord?)
    when tri
    is Triangle(v0, v1, v2, mat)
        edge1 := v1.sub(v0)
        edge2 := v2.sub(v0)
        h := ray.direction.cross(edge2)
        a := edge1.dot(h)

        # Ray parallel to triangle
        if a > -0.0001 and a < 0.0001
            return none

        f := 1.0 / a
        s := ray.origin.sub(v0)
        u := f * s.dot(h)

        if u < 0.0 or u > 1.0
            return none

        q := s.cross(edge1)
        v := f * ray.direction.dot(q)

        if v < 0.0 or u + v > 1.0
            return none

        t := f * edge2.dot(q)

        if t < t_min or t > t_max
            return none

        hit_point := ray.at(t)
        normal := edge1.cross(edge2).normalize()
        front_face := ray.direction.dot(normal) < 0.0
        face_normal := if front_face then normal else normal.mul(-1.0)

        return HitRecord(hit_point, face_normal, t, front_face, mat)
    else
        return none

# ----------------------------------------------------------------------------
# Box Intersection (AABB - Axis-Aligned Bounding Box)
# ----------------------------------------------------------------------------
func intersect_box(ray:Ray, box:Shape, t_min:Num, t_max:Num -> HitRecord?)
    when box
    is Box(min_corner, max_corner, mat)
        # Slab method
        inv_dx := if ray.direction.x.abs() > 0.0001 then 1.0 / ray.direction.x else 1000000.0
        inv_dy := if ray.direction.y.abs() > 0.0001 then 1.0 / ray.direction.y else 1000000.0
        inv_dz := if ray.direction.z.abs() > 0.0001 then 1.0 / ray.direction.z else 1000000.0
        inv_d := Vec3(inv_dx, inv_dy, inv_dz)

        t0 := min_corner.sub(ray.origin).mul_vec(inv_d)
        t1 := max_corner.sub(ray.origin).mul_vec(inv_d)

        tmin := (t0.x _min_ t1.x) _max_ ((t0.y _min_ t1.y) _max_ (t0.z _min_ t1.z))
        tmax := (t0.x _max_ t1.x) _min_ ((t0.y _max_ t1.y) _min_ (t0.z _max_ t1.z))

        if tmax < tmin or tmax < t_min or tmin > t_max
            return none

        t := if tmin > t_min then tmin else tmax
        if t < t_min or t > t_max
            return none

        hit_point := ray.at(t)

        # Compute normal based on which face was hit
        center := min_corner.add(max_corner).mul(0.5)
        local := hit_point.sub(center)
        size := max_corner.sub(min_corner).mul(0.5)

        # Find the axis with the largest relative component
        dx := (local.x / size.x).abs()
        dy := (local.y / size.y).abs()
        dz := (local.z / size.z).abs()

        normal := Vec3(0.0, 0.0, 0.0)
        if dx > dy and dx > dz
            nx := if local.x > 0.0 then 1.0 else -1.0
            normal = Vec3(nx, 0.0, 0.0)
        else if dy > dz
            ny := if local.y > 0.0 then 1.0 else -1.0
            normal = Vec3(0.0, ny, 0.0)
        else
            nz := if local.z > 0.0 then 1.0 else -1.0
            normal = Vec3(0.0, 0.0, nz)

        front_face := ray.direction.dot(normal) < 0.0
        face_normal := if front_face then normal else normal.mul(-1.0)

        return HitRecord(hit_point, face_normal, t, front_face, mat)
    else
        return none

# ----------------------------------------------------------------------------
# Generic shape intersection dispatcher
# ----------------------------------------------------------------------------
func intersect_shape(ray:Ray, shape:Shape, t_min:Num, t_max:Num -> HitRecord?)
    when shape
    is Sphere
        return intersect_sphere(ray, shape, t_min, t_max)
    is Plane
        return intersect_plane(ray, shape, t_min, t_max)
    is Triangle
        return intersect_triangle(ray, shape, t_min, t_max)
    is Box
        return intersect_box(ray, shape, t_min, t_max)

# ----------------------------------------------------------------------------
# Scene: Collection of shapes
# ----------------------------------------------------------------------------
struct Scene(shapes:[Shape], background:Spectrum)

    # Test ray against all shapes, return closest hit
    func hit(scene:Scene, ray:Ray, t_min:Num, t_max:Num -> HitRecord?)
        closest_hit : HitRecord? = none
        closest_t := t_max

        for shape in scene.shapes
            hit := intersect_shape(ray, shape, t_min, closest_t)
            if hit
                closest_hit = hit
                closest_t = hit.t

        return closest_hit

# ============================================================================
# PHASE 3: RAY TRACING CORE
# ============================================================================

# ----------------------------------------------------------------------------
# Random number generation
# ----------------------------------------------------------------------------
# Global state for simple LCG random number generator
_random_state := @1234567890

func random(-> Num)
    # Linear Congruential Generator
    _random_state[] = (_random_state[] * 1103515245 + 12345) mod 2147483648
    return Num(_random_state[]) / 2147483648.0

func random_range(min:Num, max:Num -> Num)
    return min + (max - min) * random()

func random_unit_vector(-> Vec3)
    # Generate random point in unit sphere using rejection sampling
    attempts := 0
    while attempts < 100
        p := Vec3(
            random_range(-1.0, 1.0),
            random_range(-1.0, 1.0),
            random_range(-1.0, 1.0)
        )
        if p.length() < 1.0
            return p.normalize()
        attempts += 1
    # Fallback (should rarely happen)
    return Vec3(0.0, 1.0, 0.0)

# ----------------------------------------------------------------------------
# Schlick's approximation for Fresnel reflectance
# ----------------------------------------------------------------------------
func schlick_reflectance(cosine:Num, ior:Num -> Num)
    r0 := ((1.0 - ior) / (1.0 + ior)) ^ 2.0
    return r0 + (1.0 - r0) * ((1.0 - cosine) ^ 5.0)

# ----------------------------------------------------------------------------
# Core ray tracing function - traces a single ray at one wavelength
# ----------------------------------------------------------------------------
func trace_ray(ray:Ray, scene:Scene, wavelength_idx:Int, depth:Int -> Num)
    # Depth limit to prevent infinite recursion
    if depth <= 0
        return 0.0

    # Check for intersection
    hit := scene.hit(ray, 0.001, 1000000.0)
    if not hit
        # Return background intensity for this wavelength
        return scene.background.at_index(wavelength_idx)

    rec := hit!
    mat := rec.material
    wavelength_nm := Spectrum.wavelength_for_index(wavelength_idx)

    # Handle material response
    when mat
    is Emissive(emission)
        return emission.at_index(wavelength_idx)

    is Diffuse(reflectance)
        # Lambertian diffuse reflection
        scatter_direction := rec.normal.add(random_unit_vector())
        scattered_ray := Ray(rec.point, scatter_direction.normalize())

        incoming := trace_ray(scattered_ray, scene, wavelength_idx, depth - 1)
        return reflectance.at_index(wavelength_idx) * incoming

    is Metal(reflectance, fuzz)
        # Specular reflection with optional fuzziness
        reflected := rec.normal.reflect(ray.direction.normalize())
        fuzzed := reflected.add(random_unit_vector().mul(fuzz))
        scattered_ray := Ray(rec.point, fuzzed.normalize())

        if scattered_ray.direction.dot(rec.normal) > 0.0
            incoming := trace_ray(scattered_ray, scene, wavelength_idx, depth - 1)
            return reflectance.at_index(wavelength_idx) * incoming
        else
            return 0.0

    is Dielectric(reflectance, ior_coeffs)
        # Wavelength-dependent refraction (dispersion)
        ior := mat.ior_at_wavelength(wavelength_nm)
        refraction_ratio := if rec.front_face then (1.0 / ior) else ior

        unit_direction := ray.direction.normalize()
        cos_theta := (unit_direction.mul(-1.0).dot(rec.normal)) _min_ 1.0
        sin_theta := (1.0 - cos_theta * cos_theta).sqrt() or 0.0

        # Check for total internal reflection
        cannot_refract := refraction_ratio * sin_theta > 1.0

        # Schlick's approximation for Fresnel
        use_reflection := cannot_refract or schlick_reflectance(cos_theta, refraction_ratio) > random()

        direction := if use_reflection
            rec.normal.reflect(unit_direction)
        else
            refracted_maybe := unit_direction.refract(rec.normal, refraction_ratio)
            if refracted_maybe
                refracted_maybe
            else
                rec.normal.reflect(unit_direction)

        scattered_ray := Ray(rec.point, direction)
        incoming := trace_ray(scattered_ray, scene, wavelength_idx, depth - 1)
        return reflectance.at_index(wavelength_idx) * incoming

# ============================================================================
# PHASE 4: COLOR SCIENCE (CIE 1931 & RGB CONVERSION)
# ============================================================================

# ----------------------------------------------------------------------------
# RGB and XYZ color structs
# ----------------------------------------------------------------------------
struct RGB(r:Num, g:Num, b:Num)

struct XYZ(X:Num, Y:Num, Z:Num)

# ----------------------------------------------------------------------------
# CIE 1931 2-degree standard observer color matching functions
# Data for 380-780nm at 5nm intervals (81 values)
# ----------------------------------------------------------------------------
struct ColorMatchingFunctions(x_bar:[Num], y_bar:[Num], z_bar:[Num])

    func standard_observer(-> ColorMatchingFunctions)
        # CIE 1931 color matching functions (380-780nm @ 5nm)
        x_bar := [
            0.001368, 0.002236, 0.004243, 0.007650, 0.014310,
            0.023190, 0.043510, 0.077630, 0.134380, 0.214770,
            0.283900, 0.328500, 0.348280, 0.348060, 0.336200,
            0.318700, 0.290800, 0.251100, 0.195360, 0.142100,
            0.095640, 0.057950, 0.032010, 0.014700, 0.004900,
            0.002400, 0.009300, 0.029100, 0.063270, 0.109600,
            0.165500, 0.225750, 0.290400, 0.359700, 0.433450,
            0.512050, 0.594500, 0.678400, 0.762100, 0.842500,
            0.916300, 0.978600, 1.026300, 1.056700, 1.062200,
            1.045600, 1.002600, 0.938400, 0.854450, 0.751400,
            0.642400, 0.541900, 0.447900, 0.360800, 0.283500,
            0.218700, 0.164900, 0.121200, 0.087400, 0.063600,
            0.046770, 0.032900, 0.022700, 0.015840, 0.011359,
            0.008111, 0.005790, 0.004109, 0.002899, 0.002049,
            0.001440, 0.001000, 0.000690, 0.000476, 0.000332,
            0.000235, 0.000166, 0.000117, 0.000083, 0.000059,
            0.000042
        ]

        y_bar := [
            0.000039, 0.000064, 0.000120, 0.000217, 0.000396,
            0.000640, 0.001210, 0.002180, 0.004000, 0.007300,
            0.011600, 0.016840, 0.023000, 0.029800, 0.038000,
            0.048000, 0.060000, 0.073900, 0.090980, 0.112600,
            0.139020, 0.169300, 0.208020, 0.258600, 0.323000,
            0.407300, 0.503000, 0.608200, 0.710000, 0.793200,
            0.862000, 0.914850, 0.954000, 0.980300, 0.994950,
            1.000000, 0.995000, 0.978600, 0.952000, 0.915400,
            0.870000, 0.816300, 0.757000, 0.694900, 0.631000,
            0.566800, 0.503000, 0.441200, 0.381000, 0.321000,
            0.265000, 0.217000, 0.175000, 0.138200, 0.107000,
            0.081600, 0.061000, 0.044580, 0.032000, 0.023200,
            0.017000, 0.011920, 0.008210, 0.005723, 0.004102,
            0.002929, 0.002091, 0.001484, 0.001047, 0.000740,
            0.000520, 0.000361, 0.000249, 0.000172, 0.000120,
            0.000085, 0.000060, 0.000042, 0.000030, 0.000021,
            0.000015
        ]

        z_bar := [
            0.006450, 0.010550, 0.020050, 0.036210, 0.067850,
            0.110200, 0.207400, 0.371300, 0.645600, 1.039050,
            1.385600, 1.622960, 1.747060, 1.782600, 1.772110,
            1.744100, 1.669200, 1.528100, 1.287640, 1.041900,
            0.812950, 0.616200, 0.465180, 0.353300, 0.272000,
            0.212300, 0.158200, 0.111700, 0.078250, 0.057250,
            0.042160, 0.029840, 0.020300, 0.013400, 0.008750,
            0.005750, 0.003900, 0.002750, 0.002100, 0.001800,
            0.001650, 0.001400, 0.001100, 0.001000, 0.000800,
            0.000600, 0.000340, 0.000240, 0.000190, 0.000100,
            0.000050, 0.000030, 0.000020, 0.000010, 0.000000,
            0.000000, 0.000000, 0.000000, 0.000000, 0.000000,
            0.000000, 0.000000, 0.000000, 0.000000, 0.000000,
            0.000000, 0.000000, 0.000000, 0.000000, 0.000000,
            0.000000, 0.000000, 0.000000, 0.000000, 0.000000,
            0.000000, 0.000000, 0.000000, 0.000000, 0.000000,
            0.000000
        ]

        return ColorMatchingFunctions(x_bar, y_bar, z_bar)

# ----------------------------------------------------------------------------
# Convert spectrum to CIE XYZ color space
# ----------------------------------------------------------------------------
func spectrum_to_xyz(spectrum:Spectrum, cmf:ColorMatchingFunctions -> XYZ)
    X := 0.0
    Y := 0.0
    Z := 0.0

    for i in _SPECTRUM_INDICES
        intensity := spectrum.at_index(i)
        X += intensity * cmf.x_bar[i]!
        Y += intensity * cmf.y_bar[i]!
        Z += intensity * cmf.z_bar[i]!

    # Normalize by sum of y_bar
    normalizer := 0.0
    for y in cmf.y_bar
        normalizer += y

    return XYZ(X / normalizer, Y / normalizer, Z / normalizer)

# ----------------------------------------------------------------------------
# Convert CIE XYZ to sRGB
# ----------------------------------------------------------------------------
func xyz_to_rgb(xyz:XYZ -> RGB)
    # sRGB D65 transformation matrix
    r := 3.2406 * xyz.X - 1.5372 * xyz.Y - 0.4986 * xyz.Z
    g := -0.9689 * xyz.X + 1.8758 * xyz.Y + 0.0415 * xyz.Z
    b := 0.0557 * xyz.X - 0.2040 * xyz.Y + 1.0570 * xyz.Z

    # Clamp to [0, 1]
    r = (r _max_ 0.0) _min_ 1.0
    g = (g _max_ 0.0) _min_ 1.0
    b = (b _max_ 0.0) _min_ 1.0

    return RGB(r, g, b)

# ----------------------------------------------------------------------------
# sRGB gamma correction
# ----------------------------------------------------------------------------
func gamma_correct(linear:Num -> Num)
    if linear <= 0.0031308
        return 12.92 * linear
    else
        return 1.055 * (linear ^ (1.0 / 2.4)) - 0.055

# ----------------------------------------------------------------------------
# Convenience: Spectrum to RGB conversion
# ----------------------------------------------------------------------------
func spectrum_to_rgb(spectrum:Spectrum, cmf:ColorMatchingFunctions -> RGB)
    xyz := spectrum_to_xyz(spectrum, cmf)
    return xyz_to_rgb(xyz)

# ============================================================================
# PHASE 5: CAMERA & RENDERING
# ============================================================================

# ----------------------------------------------------------------------------
# Camera struct
# ----------------------------------------------------------------------------
struct Camera(
    origin:Vec3,
    lower_left_corner:Vec3,
    horizontal:Vec3,
    vertical:Vec3
)

    func from_parameters(
        lookfrom:Vec3,
        lookat:Vec3,
        vup:Vec3,
        vfov_degrees:Num,
        aspect_ratio:Num
        -> Camera
    )
        theta := vfov_degrees * Num.PI / 180.0
        h := (theta / 2.0).tan() or 1.0
        viewport_height := 2.0 * h
        viewport_width := aspect_ratio * viewport_height

        w := lookfrom.sub(lookat).normalize()
        u := vup.cross(w).normalize()
        v := w.cross(u)

        origin := lookfrom
        horizontal := Vec3.mul(u, viewport_width)
        vertical := Vec3.mul(v, viewport_height)
        temp1 := Vec3.sub(origin, Vec3.mul(horizontal, 0.5))
        temp2 := Vec3.sub(temp1, Vec3.mul(vertical, 0.5))
        lower_left_corner := Vec3.sub(temp2, w)

        return Camera(origin, lower_left_corner, horizontal, vertical)

    func get_ray(cam:Camera, u:Num, v:Num -> Ray)
        temp1 := Vec3.add(cam.lower_left_corner, Vec3.mul(cam.horizontal, u))
        temp2 := Vec3.add(temp1, Vec3.mul(cam.vertical, v))
        direction := Vec3.sub(temp2, cam.origin)
        return Ray(cam.origin, Vec3.normalize(direction))

# ----------------------------------------------------------------------------
# Main rendering and writing (streaming approach to avoid array building)
# ----------------------------------------------------------------------------
func render_and_write(
    scene:Scene,
    camera:Camera,
    width:Int,
    height:Int,
    samples_per_pixel:Int,
    max_depth:Int,
    cmf:ColorMatchingFunctions
)
    total_pixels := width * height

    say("Rendering $width x $height image...")
    say("Samples per pixel: $samples_per_pixel")
    say("Max ray depth: $max_depth")
    say("Total pixels: $total_pixels")
    say("")

    # Initialize output files with headers
    (./output.ppm).write("P3\n$width $height\n255\n")
    (./output_spectral.txt).write("# Spectral Ray Tracer Output\n# Width: $width, Height: $height\n\n")

    j := 1
    while j <= height
        if j mod 2 == 1
            progress := Num(j - 1) / Num(height) * 100.0
            say("Progress: $(progress.round())% (row $j / $height)")

        i := 1
        while i <= width
            # Accumulate spectral data for this pixel
            pixel_intensities := @Spectrum.BLACK.intensities

            # Multi-sample anti-aliasing
            sample := 1
            while sample <= samples_per_pixel
                u := (Num(i - 1) + random()) / Num(width - 1)
                v := (Num(height - j) + random()) / Num(height - 1)

                ray := camera.get_ray(u, v)

                # Trace each wavelength independently
                for wl_idx in _SPECTRUM_INDICES
                    color := trace_ray(ray, scene, wl_idx, max_depth)
                    pixel_intensities[wl_idx] = pixel_intensities[wl_idx]! + color

                sample += 1

            # Average samples
            scale := 1.0 / Num(samples_per_pixel)
            pixel_spectrum := Spectrum(pixel_intensities[])
            final_spectrum := pixel_spectrum.scale(scale)

            # Write this pixel to PPM
            rgb := spectrum_to_rgb(final_spectrum, cmf)
            r := gamma_correct(rgb.r)
            g := gamma_correct(rgb.g)
            b := gamma_correct(rgb.b)
            ir := (Int((256.0 * r).floor()) _min_ 255) _max_ 0
            ig := (Int((256.0 * g).floor()) _min_ 255) _max_ 0
            ib := (Int((256.0 * b).floor()) _min_ 255) _max_ 0
            (./output.ppm).append("$ir $ig $ib\n")

            # Write spectral data for this pixel
            (./output_spectral.txt).append("Pixel($i,$j):\n")
            for wl_idx in _SPECTRUM_INDICES
                wavelength := Spectrum.wavelength_for_index(wl_idx)
                intensity := final_spectrum.intensities[wl_idx]!
                (./output_spectral.txt).append("  $(wavelength)nm: $intensity\n")

            i += 1

        j += 1

    say("")
    say("Rendering complete!")
    say("")
    say("Output files written:")
    say("  - output.ppm")
    say("  - output_spectral.txt")

# ============================================================================
# PHASE 7: MAIN FUNCTION & SCENE SETUP
# ============================================================================

func main()
    say("=================================================")
    say("  Spectral Ray Tracer in Tomo")
    say("  Full wavelength simulation (380-780nm)")
    say("=================================================")
    say("")

    # Image parameters (reduced for testing array building limitation)
    aspect_ratio := 16.0 / 9.0
    width := 10
    height := Int((Num(width) / aspect_ratio).round())
    samples_per_pixel := 2
    max_depth := 5

    # Camera setup
    camera := Camera.from_parameters(
        lookfrom=Vec3(0.0, 2.0, 5.0),
        lookat=Vec3(0.0, 0.0, 0.0),
        vup=Vec3(0.0, 1.0, 0.0),
        vfov_degrees=60.0,
        aspect_ratio=aspect_ratio
    )

    # Materials with spectral properties

    # Glass with dispersion (crown glass)
    # Cauchy coefficients give wavelength-dependent IOR
    glass := Material.Dielectric(
        reflectance=Spectrum.WHITE,
        ior_coefficients=[1.52, 0.00459, 0.0]
    )

    # Red diffuse material (more intensity at longer wavelengths)
    red_intensities := @Spectrum.BLACK.intensities
    for i in _SPECTRUM_INDICES
        val := if Spectrum.wavelength_for_index(i) > 600.0 then 0.8 else 0.1
        red_intensities[i] = val
    red_spectrum := Spectrum(red_intensities[])
    red_diffuse := Material.Diffuse(red_spectrum)

    # Green diffuse material (more intensity at mid wavelengths)
    green_intensities := @Spectrum.BLACK.intensities
    for i in _SPECTRUM_INDICES
        wl := Spectrum.wavelength_for_index(i)
        val := if wl > 500.0 and wl < 570.0 then 0.8 else 0.1
        green_intensities[i] = val
    green_spectrum := Spectrum(green_intensities[])
    green_diffuse := Material.Diffuse(green_spectrum)

    # Blue diffuse material (more intensity at shorter wavelengths)
    blue_intensities := @Spectrum.BLACK.intensities
    for i in _SPECTRUM_INDICES
        val := if Spectrum.wavelength_for_index(i) < 500.0 then 0.8 else 0.1
        blue_intensities[i] = val
    blue_spectrum := Spectrum(blue_intensities[])
    blue_diffuse := Material.Diffuse(blue_spectrum)

    # Metal with slight color tint
    metal := Material.Metal(Spectrum.from_value(0.9), fuzziness=0.1)

    # White light source
    light := Material.Emissive(Spectrum.from_value(3.0))

    # Ground material (gray)
    ground_material := Material.Diffuse(Spectrum.from_value(0.5))

    # Scene objects
    shapes := [
        # Ground plane
        Shape.Plane(
            point=Vec3(0.0, 0.0, 0.0),
            normal=Vec3(0.0, 1.0, 0.0),
            material=ground_material
        ),

        # Glass sphere at center (will show rainbow dispersion!)
        Shape.Sphere(
            center=Vec3(0.0, 1.0, 0.0),
            radius=1.0,
            material=glass
        ),

        # Red sphere (left)
        Shape.Sphere(
            center=Vec3(-2.5, 0.7, 0.0),
            radius=0.7,
            material=red_diffuse
        ),

        # Green sphere (right)
        Shape.Sphere(
            center=Vec3(2.5, 0.7, 0.0),
            radius=0.7,
            material=green_diffuse
        ),

        # Blue sphere (back left)
        Shape.Sphere(
            center=Vec3(-1.5, 0.5, -2.0),
            radius=0.5,
            material=blue_diffuse
        ),

        # Metal sphere (back right)
        Shape.Sphere(
            center=Vec3(1.5, 0.5, -2.0),
            radius=0.5,
            material=metal
        ),

        # Light source (small sphere above)
        Shape.Sphere(
            center=Vec3(0.0, 5.0, 2.0),
            radius=0.5,
            material=light
        ),
    ]

    # Create scene
    background := Spectrum.from_value(0.05)  # Dark background
    scene := Scene(shapes, background)

    # Initialize color matching functions
    cmf := ColorMatchingFunctions.standard_observer()

    # Render
    say("Scene setup complete!")
    say("Objects in scene:")
    say("  - Ground plane (gray diffuse)")
    say("  - Glass sphere (center, with dispersion)")
    say("  - Red sphere (left)")
    say("  - Green sphere (right)")
    say("  - Blue sphere (back left)")
    say("  - Metal sphere (back right)")
    say("  - Light source (above)")
    say("")
    say("Starting render...")
    say("")

    render_and_write(scene, camera, width, height, samples_per_pixel, max_depth, cmf)

    say("")
    say("=================================================")
    say("  Rendering Complete!")
    say("=================================================")
    say("Output files created:")
    say("  - output.ppm (RGB image)")
    say("  - output_spectral.txt (spectral data sample)")
    say("")
    say("The glass sphere should show rainbow dispersion")
    say("due to wavelength-dependent refraction!")
    say("=================================================")

