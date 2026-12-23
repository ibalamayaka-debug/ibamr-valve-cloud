# IBAMR 3D Cardiac Valve & Intracardiac Large-Deformation FSI (`ibamr-valve-cloud`)

Cloud-powered 3D large-deformation fluid-structure interaction (FSI) workbench powered by **IBAMR (`IBFEMethod` + `libMesh` + `INSStaggeredHierarchyIntegrator` + SAMRAI AMR)** on serverless cloud compute (**Modal**), with edge frame-bundle caching and time-resolved 3D WebGL playback (**Cloudflare Workers + KV + `@kitware/vtk.js`**).

- **Live Web App**: https://ibamr-valve-cloud.ibalamayaka.workers.dev
- **Modal IBAMR Endpoint**: `https://ibalamayaka-debug--ibamr-valve-3d-fastapi-app.us-east.modal.run`

## Architecture

1. **Genuine IBAMR 3D + `libMesh` Hyperelastic Solver (`/compute/cardiac_ibfe_3d.cpp`)**:
   - Compiled directly from [`IBAMR/IBAMR`](https://github.com/IBAMR/IBAMR) on top of PETSc, Hypre, SAMRAI AMR, and `libMesh` 3D `HEX8` finite elements.
   - **Constitutive Tissue Model**: Incompressible Neo-Hookean matrix + exponential Holzapfel collagen fiber reinforcement along leaflet radial struts, coupled via 4-point smoothed delta (`IB_4`) to a 2-level dynamically refined SAMRAI staggered Navier-Stokes fluid solver.
   - **7 Supported Cardiac Anatomies (12 Cached Clinical FSI Cases)**:
     - `mechanical_bileaflet`: St. Jude Bileaflet Mechanical Heart Valve (BMHV) — two flat pyrolytic-carbon tilting discs creating the classic triple-orifice systolic jet (two lateral + one high-shear central slit jet) and hinge-wake vortices.
     - `pulmonary_tricuspid`: Thin compliant 3-cusp pulmonary valve inside a dilated main pulmonary artery trunk under low-pressure right-ventricular driving gradients.
     - `bicuspid_aortic`: Sievers Type 1 congenital Bicuspid Aortic Valve (healthy/moderate + severe calcific stenosis 320 kPa) inside an eccentrically dilated ascending aortic root.
     - `tavr_bioprosthetic`: Transcatheter Aortic Valve Replacement (TAVR) supra-annular 3-cusp bioprosthesis (fresh 115 kPa + HALT thickened/degenerated 260 kPa) inside a deep 3-lobed native neo-sinus pocket.
     - `aortic_tricuspid`: 3-cusp hyperelastic aortic valve inside a tri-lobed Sinus of Valsalva root (healthy 55 kPa + calcific stenosis 260 kPa).
     - `mitral_bileaflet`: Asymmetric anterior + posterior mitral leaflets with papillary chordae tendineae tethering under biphasic E/A filling waves (healthy 28 mm + dilated myxomatous prolapse 32 mm / 30 kPa).
     - `lv_chamber`: Actively contracting hyperelastic LV myocardial chamber driving intracardiac blood ejection through an outflow valve (healthy + severe hypertensive 110 mmHg / 195 kPa stiff outflow).
2. **Time-Resolved 3D WebGL Workbench (`/frontend`)**:
   - Streams 16 full 3D snapshots packed into 4 edge-cached JSON bundles (`bundle_0..3.json` in `IBAMR_VALVE_KV`), rendering deformed leaflet Von Mises stress / large displacement, chamber cutaway shell, velocity/vorticity/pressure slices, 3D shed vortex rings, and streamlines across the cardiac cycle.
