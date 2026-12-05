# Quarter BEAVRS assembly

The first quadrant of the central assembly of the BEAVRS benchmark (universe 163: 264 fuel pins of
1.6 % enrichment, 24 guide tubes and an instrument tube, control rods withdrawn, 975 ppm boron,
566.483 K), full height from 0 to 460 cm. Lengths are in cm.

- `assembly_quarter.vtu`: the planar polygon mesh of 5153 cells. It is pin resolved and conforms
  to the pin-cell boundaries `pin_cell_edges_cm`. The quarter is 10.75182 cm wide, half of the
  assembly pitch of 21.50364 cm, which includes the gap between assemblies. BlockID is the
  polygon's column class.
- `assembly_quarter.json`: the axial material stack of each of the 13 column classes, as
  `[z_bottom, material]` runs. The material IDs are those of the BEAVRS model and of the
  cross sections in `../../xs/beavrs_assembly_8g`: 2, 3, 5, 6, 7, 10 (fuel), 16 (borated
  water), 17 and 18.
- `make_fixture.py`: writes both files from a 3D quarter-assembly mesh (`base.vtu`,
  `material_map.npz`, `mesh.json`) that internal scripts generated from the BEAVRS model. There
  is no formal validation package. The script checks the digests of these inputs. It keeps the
  polygons and the materials and rounds the axial interfaces to 1e-4 cm.

That mesh was made from the OpenMC model of the BEAVRS Python package
(<https://github.com/mit-crpg/BEAVRS>). The model is distributed under the following license.

```
Copyright (c) 2018-2025 Massachusetts Institute of Technology

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
