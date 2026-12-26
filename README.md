# Photon Mapping

A CPU implementation of the photon-mapping global illumination algorithm in C++, tested on a variation of the Cornell box.

**Course project** · 2022 · C++ · SDL · MIT

![Cornell box with a white box and a glass sphere, rendered with photon mapping](./figures/render.png)

*The test scene: a Cornell box variant with a diffuse box and a glass sphere, lit by a point light.*

## Overview

Photon mapping [1] is a two-pass global illumination algorithm. The first pass emits photons from the light sources and stores them where they hit surfaces, building the photon map. The second pass ray-traces the scene and uses the photon map to estimate the incoming flux and reflected radiance at each visible point.

This project implements both passes on the CPU and tests them on a variation of the Cornell box [2]. A glass sphere is added to show reflection and refraction.

The full write-up, with equations, figures and a perceptual evaluation, is at **[ghadj.github.io/Photon-Mapping](https://ghadj.github.io/Photon-Mapping/)**.

## Method

### Photon tracing

Photons are emitted from a diffuse point light and traced through the scene. The box walls and the box are triangles; the sphere is defined by its centre and radius. At each hit, Russian roulette decides whether a photon is reflected or absorbed. At the glass sphere, the Fresnel coefficient, using Schlick's approximation [3], decides whether it is reflected or refracted.

### Photon map

Stored photons are organised in a balanced kd-tree, so the nearest photons to any point can be found quickly.

### Rendering pass

Each pixel is ray-traced into the scene, and its colour is the radiance estimated at the closest hit:

- **Direct light** is computed separately from the point light, for accuracy.
- **Indirect light** comes from the photon map: the energy of the nearest photons, weighted by a cone filter to reduce blur at object edges.
- **The glass sphere** combines specular reflection and refraction, weighted by the Fresnel coefficient.

## Results

The write-up compares direct light computed separately with direct light taken from the photon map, and the glass sphere rendered with and without the Fresnel coefficient. It ends with a perceptual evaluation of the result.

## Getting started

### Requirements

- A C++ compiler and CMake
- SDL 1.2

### Build and run

```bash
git clone https://github.com/ghadj/Photon-Mapping.git
cd Photon-Mapping
cmake CMakeLists.txt
make
./Photon_Mapping
```

Rendering parameters are set in `src/photon_map.h`: image size (512 × 512), number of photons (50,000), nearest photons per estimate (550) and the cone-filter constant (1.2).

## Repository structure

```
src/
  photon_map.cpp     entry point: photon pass, then rendering pass
  photon_map.h       rendering parameters
  photon_tracer.h    photon emission, reflection, refraction, absorption
  kdtree.h           balanced kd-tree and nearest-photon search
  shapes.h           triangles and spheres, ray intersection
  test_model.h       the Cornell box test scene
  utils.h            shared helpers
libs/                SDL helper and the GLM maths library
figures/             figures used in this README
```

## Context

Developed in 2022 as a course project.

## References

1. H. W. Jensen. Global Illumination using Photon Maps. *Rendering Techniques '96 (Eurographics Workshop on Rendering)*, pp. 21–30, 1996. [doi:10.1007/978-3-7091-7484-5_3](https://doi.org/10.1007/978-3-7091-7484-5_3)
2. C. M. Goral, K. E. Torrance, D. P. Greenberg and B. Battaile. Modeling the interaction of light between diffuse surfaces. *SIGGRAPH '84*, pp. 213–222, 1984. [doi:10.1145/800031.808601](https://doi.org/10.1145/800031.808601)
3. C. Schlick. An Inexpensive BRDF Model for Physically-based Rendering. *Computer Graphics Forum*, 13(3):233–246, 1994. [doi:10.1111/1467-8659.1330233](https://doi.org/10.1111/1467-8659.1330233)

The write-up lists further sources.

## Acknowledgements

- [GLM](https://github.com/g-truc/glm), included in `libs/glm` under its own MIT license.

## License

[MIT](LICENSE) © 2022 Georgios Hadjiantonis
