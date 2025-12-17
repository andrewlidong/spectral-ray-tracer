# Spectral Ray Tracer in Tomo

A physically-based spectral ray tracer written in the [Tomo programming language](https://github.com/bruce-hill/tomo) that simulates light at 81 wavelengths (380-780nm at 5nm intervals) with full support for reflections, refractions with dispersion, shadows, and diffuse lighting.

## Features

- **Full Spectral Simulation**: Traces light at 81 discrete wavelengths across the visible spectrum
- **Physical Dispersion**: Glass materials use the Cauchy equation for wavelength-dependent refractive indices, producing rainbow effects
- **CIE 1931 Color Matching**: Proper spectral-to-RGB conversion using standard observer color matching functions
- **Multiple Materials**:
  - Diffuse (Lambertian reflection)
  - Metal (specular reflection with optional fuzziness)
  - Dielectric (glass with wavelength-dependent refraction)
  - Emissive (light sources)
- **Geometry Support**: Spheres, planes, triangles, and axis-aligned boxes
- **Dual Output**: Generates both RGB images (PPM format) and raw spectral data files

## Technical Details

### Spectral Rendering
- 81 wavelength bins from 380-780nm at 5nm intervals
- Each ray traces independently per wavelength for accurate dispersion
- Cauchy equation for refractive index: n(λ) = A + B/λ² + C/λ⁴

### Color Science
- CIE 1931 XYZ color space integration
- sRGB color space transformation with D65 white point
- Proper gamma correction (sRGB transfer function)

### Ray Tracing
- Recursive path tracing with configurable depth limit
- Fresnel reflectance using Schlick approximation
- Cosine-weighted hemisphere sampling for diffuse surfaces
- Anti-aliasing via multi-sample per pixel

## Usage

```bash
tomo spectral_ray_tracer.tm
```

This will generate:
- `output.ppm` - RGB image viewable in standard image viewers
- `output_spectral.txt` - Spectral intensity data for each wavelength per pixel

## Requirements

- [Tomo compiler](https://github.com/bruce-hill/tomo) installed and in PATH

## Example Output

The included example scene contains:
- Ground plane (gray diffuse)
- Glass sphere showing chromatic aberration from dispersion
- Colored diffuse spheres (red, green, blue)
- Metal sphere with reflections
- Emissive light source

See `examples/` directory for sample renders.

## Implementation Notes

### Tomo Language Challenges
The implementation works around several Tomo language limitations:
- No dynamic array building with concatenation
- Uses streaming file writes with `.append()` instead of building arrays in memory
- All Int conversions require explicit `.floor()` or `.round()`

### Performance
- Current settings: 10×6 pixels, 2 samples/pixel, max depth 5
- Renders in under a second
- Can be scaled up by editing image parameters in `main()`

## Future Enhancements

- [ ] Importance sampling weighted by luminosity function
- [ ] BVH acceleration structure for larger scenes
- [ ] HDR output formats
- [ ] Scene file loading (JSON)
- [ ] Volumetric effects
- [ ] Fluorescence modeling
- [ ] Larger resolution support (requires solving array building limitation)

## License

MIT

## Acknowledgments

Built as a demonstration of spectral rendering techniques in the Tomo programming language.
