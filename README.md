<div align="center">
  <img src="https://github.com/JWock82/Pynite/raw/main/Resources/Full Logo No Buffer.png" width=40% align="center"/>
  <br>
  <h1>Simple Finite Element Analysis in Python</h1>
</div>

![Build Status](https://github.com/JWock82/Pynite/actions/workflows/build-and-test.yml/badge.svg)
[![codecov](https://codecov.io/gh/JWock82/Pynite/branch/main/graph/badge.svg?token=ZH18US3A7P)](https://codecov.io/gh/JWock82/Pynite)
![PyPI - Python Version](https://img.shields.io/pypi/pyversions/PyniteFEA)
![PyPI - Downloads](https://img.shields.io/pypi/dm/PyNiteFEA?cacheSeconds=172800)
<img alt="GitHub code size in bytes" src="https://img.shields.io/github/languages/code-size/JWock82/Pynite">
![GitHub last commit](https://img.shields.io/github/last-commit/JWock82/Pynite)
![GitHub](https://img.shields.io/github/license/JWock82/Pynite)
[![Documentation Status](https://readthedocs.org/projects/pynite/badge/?version=latest)](https://pynite.readthedocs.io/en/latest/?badge=latest)

An easy to use elastic 3D structural engineering finite element analysis library for Python.

# Installation
The easiest way to install Pynite is with pip: `pip install PyniteFEA[all]`.

For a more detailed discussion on installation options and dependencies see https://pynite.readthedocs.io/en/latest/installation.html

# Current Capabilities
* 3D static analysis of elastic structures.
* P-&Delta; analysis of frame type structures.
* Modal analysis of frame type structures.
* Nonlinear pushover analysis of steel frames.
* Member point loads, linearly varying distributed loads, and nodal loads are supported.
* Classify loads by load case and create load combinations from load cases.
* Produces shear, moment, and deflection results and diagrams for each member.
* Automatic handling of internal nodes on frame members (physical members).
* Tension-only and compression-only elements.
* Spring elements: two-way, tension-only, and compression-only.
* Spring supports: two-way and one-way.
* Quadrilateral plate elements (DKMQ formulation).
* Rectangular plate elements (12-term polynomial formulation).
* Basic meshing algorithms for some common shapes and for openings in rectangular meshes.
* Reports support reactions.
* Rendering of model geometry, supports, load cases, load combinations, and deformed shapes.
* Advanced tools for modeling and analyzing complex shear walls and mat foundations.
* Generates PDF reports for models and model results.

# Project Objectives
As I've gotten into the structural engineering profession, I've found there's a need for an easy to use open-source finite element package. I hope to help fill that need by prioritizing the following:

1. Accuracy: There are no guarantees Pynite is error free, but accuracy and correctness are a priority. When bugs or errors are identified, top priority will be given to eliminate them. Pynite's code is frequently reviewed, and its output is tested against a suite of textbook problems with known solutions using continuous integration (CI) anytime a change to the code base is made. If you do happen to find an error, please report it as an issue.

2. Simplicity: There are other finite element alternatives out there with many more capabilities, but they are often lacking in documentation, written in difficult languages, or require extensive knowledge of finite element theory and/or element formulations to use. Pynite is not intended to be the most technically advanced solver out there. Rather, the goal is to provide a robust yet simple general purpose package.

4. Improvement: Pynite is getting better at what it does. Each new feature provides leverage to build upon previous features in more elaborate ways. Key to improvement is (a) maintaining the core features that other features rely on, and (b) adding new features that are solid stepping stones to other features. Improvement most often happens by getting the small and simple things right incrementally, rather than with sweeping overhauls all at once.

5. Collaboration: The key to good collaboration is keeping it simple. There are many simple ways to contribute. Issue reports for bugs and errors are very helpful. One easy way to contribute is to add to or improve the library of simple example problems in the `Examples` folder. In the last year AI has changed the pace at which pull requests are being submitted. Agents are proposing sweeping changes to Pynite frequently, and these pull requests are difficult to accept. Bite-sized pull requests are best. Large pull requests that touch a lot of production code may get declined. For larger feature contributions, please break it into multiple small pull requests that gradually implement the new feature.

# Support
Whether you just need help getting started with Pynite, or are looking to build something more complex, there are a few resources available:
* The examples in the "Examples" folder in this repository cover a variety of simple problems. The comments in the examples provide additional guidance on how Pynite works.
* Documentation is a work in progress and can be found on readthedocs here: https://pynite.readthedocs.io/en/latest/index.html.
* If you're looking for more direct guidance on using Pynite, or for help coding a project, I am available on a private consulting basis. You can reach out to me directly at Building.Code@outlook.com to discuss options.

# Sponsors
Pynite is downloaded hundreds of thousands of times a month. If your company relies on Pynite in production, or if it's saved you time on a project, please consider sponsoring its continued development through [GitHub Sponsors](https://github.com/sponsors/JWock82). Sponsorships directly fund the time spent fixing bugs, reviewing pull requests, and building new features.

A special thanks to our sponsors:
* [@edson-gusmoes](https://github.com/edson-gusmoes)

Want your name (or your company's) featured here? [Become a sponsor](https://github.com/sponsors/JWock82) and open a pull request adding yourself to this list!

# Example Projects
Here's a list of projects that use Pynite:

* Building Code (https://building-code.herokuapp.com/) - This one is my personal side project.
* Standard Solver (https://www.standardsolver.com/)
* Civils.ai (https://civils.ai/1/free-3D-finite-element-structural-analysis)
* Phaenotyp (https://github.com/bewegende-Architektur/Phaenotyp) (https://youtu.be/shloSw9HjVI)

# What's New?
3.4.1
* Fixed enforced nodal displacements (e.g. support settlements) being lost when merging duplicate nodes. Results from affected models should be rechecked (Issue #384).
* `merge_duplicate_nodes()` now raises a `ValueError` if the nodes being merged have different enforced displacements in the same direction. Previously one value was dropped without warning.
* Fixed bending moments and shears reported by rectangular plates (`add_plate` and `element_type='Rect'` meshes). `kx_mod`/`ky_mod` were wrongly applied to them, so moments could be reported too low when modifiers below 1.0 were used. Mxy was also overstated, by about 10% for a Poisson's ratio of 0.3. Displacements, reactions, and quads were not affected. Results from affected models should be rechecked.
* **Sign change:** rectangular plates (`add_plate` and `element_type='Rect'` meshes) now report Mx, My and Mxy with the same sign as quads. Positive Mx and My cause tension on the local +z face. The signs had been opposite since the quad element was rewritten in 2024. The sign change itself does not affect magnitudes, shears, or quads. If your code uses the sign of `Rect` plate moments, or `max_moment()`/`min_moment()` on `Rect` meshes, please review it.
* Fixed tension-only and compression-only members with axial member loads (including self-weight) sometimes switching on and off until the analysis failed with a divergence error. Members are now deactivated based on their average axial force, which is also how they are reactivated. Pushover load steps are not affected (Issue #394).
* Fixed quad moments, shears, and membrane stresses reported in global coordinates (`local=False`, or directions such as `'MX'`, `'QY'` and `'SX'`). `MY` could have the wrong sign, shear components could be missing, and any component could be wrong for some quad orientations. With recent versions of NumPy these calls raised a `TypeError` instead. Local results, which are the default, were not affected. If you used global quad results, they should be rechecked.
* Clarified that global quad shears `QX`, `QY` and `QZ` are out-of-plane shears named for the normal of the face they act on, not for the direction of the force.
* Fixed `max_moment('MZ')` and `min_moment('MZ')` for meshes, which returned `MXY` instead of `MZ`. Global quad moments (`moment(local=False)`) now return `[[MX], [MY], [MZ]]` instead of `[[MX], [MY], [MXY]]`, so the third value has a different meaning. Use the local `Mxy` for twisting moments. If you used `'MZ'` results, they should be rechecked.
* Fixed rectangular plates (`add_plate` and `element_type='Rect'` meshes) ignoring `local=False`. Global moments, shears, and membrane stresses were returned in local coordinates without warning, including from directions such as `'MX'`, `'QY'` and `'SX'` in mesh results and contours. Results were only right where the plate's local axes matched the global axes. Local results were not affected. If you used global results for rectangular plates, they should be rechecked.
* Global membrane stresses for quads and rectangular plates (`membrane(local=False)`) now return `[[SX], [SY], [SZ]]` instead of `[[SX], [SY], [SXY]]`, so the third value has a different meaning. Use the local `Txy` for in-plane shear. `max_membrane()` and `min_membrane()` now accept `'SZ'`, which gives vertical stress in walls when Z is up.
* `max_membrane()` and `min_membrane()` now accept `'Txy'` for in-plane shear, matching the name used for contours. `'Sxy'` still works.
* `max_shear()` and `min_shear()` now accept `'QZ'`. The `pyvista` renderer now draws `'MZ'`, `'QZ'` and `'SZ'` contours. `'MZ'` and `'QZ'` were accepted before, but nothing was drawn.

3.4.0
* `analyze_linear()` with the sparse solver now factorizes the stiffness matrix once and reuses it for every load combination, instead of refactorizing it for each one. Models with many load combinations solve noticeably faster. Results are unchanged, and unstable models are still reported.
* Fixed the drilling (in-plane rotation) stiffness of plate and quad elements. The weak spring that stabilizes the drilling degree of freedom resisted rigid body rotation, so models with beams connected to plates or quads could show small moment imbalances in the statics check (Issue #102). The spring now acts on the difference between a node's drilling rotation and the element's in-plane rotation. Statics checks now balance, and results for most models change by much less than 0.1%.
* Faster quad analysis: quads with no pressure in a load combination skip the fixed-end reaction calculation, and quad coordinate transformations use transposes instead of matrix inversions.
* The PyVista renderer's `screenshot()` now returns an image for display in Jupyter when `filepath='console'` (or a `BytesIO` with `'BytesIO'`), matching the VTK renderer, instead of writing a file with that name.
* Fixed reactions at one-way (tension/compression-only) support springs in models with more than one load combination. Every combination used the spring states from the last one solved, so reactions and mat foundation soil pressures could be wrong, and sometimes too low, for the others. Displacements were not affected. Results from affected models should be rechecked (Issue #380).
* Corrected the documentation for one-way support springs. It described `direction='+'` as compression-only, but `'+'` resists positive movement only. With Y up, a soil spring that resists downward movement needs `direction='-'`. Models based on the old example should be checked.
* `analyze_linear()` and `analyze_modal()` now raise a `ValueError` if the model has tension-only or compression-only members or springs, one-way support springs, or mat foundations. Previously they treated them as two-way without warning. Use `analyze()` or `analyze_PDelta()` instead of `analyze_linear()` for these models. For modal analysis, replace them with two-way elements that represent the stiffness you want.
* Fixed a crash when a model that had already run a pushover analysis was analyzed again. A later `analyze_PDelta()`, or a second pushover with `P_Delta=True`, raised a `KeyError` because the model was still flagged with the pushover's solution type. Each analysis now clears it first.

3.3.0
* Pushover analysis has been overhauled and is now validated against the published first- and second-order inelastic examples of *Matrix Structural Analysis, 2nd Edition* (McGuire, Gallagher & Ziemian): Examples 8.6, 10.4 through 10.8, and 12.5. These examples are now part of Pynite's test suite.
* Pushover analysis now detects collapse. When plastic hinges form a mechanism, or the structure reaches a stability limit point, the analysis stops and reports the collapse load. Previously, results past collapse were unreliable.
* Added `FEModel3D.pushover_results()`, which reports how a pushover analysis ended (`'completed'`, `'target_displacement_reached'`, `'mechanism'`, `'limit_point'`, or `'unstable'`), the load factor reached, and the order in which plastic hinges formed and unloaded.
* Second-order pushover analysis (`P_Delta=True`) now follows the structure's deformed shape, so axial forces tilt with the members carrying them. Previously, when the pushover loads increased the members' axial forces, sway was underestimated and second-order collapse loads were overestimated (unconservative). The model's node coordinates are left unchanged by the analysis.
* Fixed several pushover bugs: enforced support displacements were re-applied on every load step; plastic hinges with negative moments or axial forces deformed in the wrong direction; member loads in the pushover load combination produced incorrect member end forces; and the axial force used for P-Delta effects was doubled.
* Fixed the default numerical yield surface gradient (`Section.G`) used by custom sections. It returned a result the solver could not use, and was inaccurate in SI units.
* Added the `mechanism_tol` parameter to `analyze_pushover`. All load factors in the pushover load combination must now be equal and positive, since the factor sets the size of each pushover step.
* Fixed shear wall `kx_mod` being mixed up with `thickness`.
* Quads and plates now store their materials.

3.2.2
* More performance improvements. Large models solve faster.
* Member plot vertical axis labels now identify the plotted direction.
* Correction to member mass lumping formulation.
* Fixed nodal loads being lost when merging duplicate nodes.
* Fixed shared default control points between mat foundations.
* Fixed `delete_loads()` retaining shear wall and mat foundation helper loads.
* Fixed mesh result envelopes selected by load combination tags.
* Fixed object loss when renaming nodes and elements with overlapping numbered names.
* Fixed shared default load factors between directly created load combinations.
* Fixed member result arrays when sampling physical members sparsely.

3.2.1
* Fixed load combination handling in VTK nodal load and displacement exports.
* Replaced inneficient member `T` matrix inversions with transposes.
* Fixed local member load transformations when calculating modal mass.
* Corrected the centroid calculation for linearly varying distributed loads used to locate lumped mass.
* Fixed node deletion to remove connected spring elements.

3.2.0
* Added shear wall pier top results and coupling beam right hand side results to the pier/coupling beam force results output.
* Adjusted shear wall pier and coupling beam internal force results sign convention to match the sign convention used for members.
* Added targeted testing for shear wall pier and coupling beam sign convention and load magnitudes.
* Added shear wall docstrings and a readthedocs documentation page.
* Inactive tension-only and compression-only members and springs are now modeled with zero stiffness rather than zeroed local forces. They still ride along with their end nodes, so their local displacements and deflections are always available. Any member loads on an inactive member (e.g. self weight) are now carried through to its end forces and to the support reactions.
* Member shear, moment, axial, and torque results are now available for inactive members and are consistent between the point, max/min, and array methods. Inactive members still report a straight-line deflection between their end nodes.

3.1.0
* Improved detection of unstable structures.
* Bug fix for shear walls. Shear walls were erroneously tracking other plates in the model for internal pier/coupling beam force summations, rather than just the plates related to the individual shear wall.

3.0.0
* Added pushover analysis! Currently, only steel sections are supported for pushover analysis. The assumed interaction equation used to estimate plastic behavior is currently calibrated toward I-shaped members.
* Refactored all elastic stiffness matrix references from `K` and `k` to `Ke` and `ke`. Most users will not notice this change. Power users who were accessing the stiffness matrices directly will want to note this refactor.  This clarifies the code base by indicating which type of stiffness these matrices represent, and reduces ambiguity in preparation for addition of further geometric `Kg/kg` and plastic `Km/km` stiffness matrices.
* User's can now control the size of member plots.
* Improved `ShearWall.screenshots()` method. Added coupling beam plots. Added the ability to use the `VTK` renderer instead of the `pyvista` renderer for screenshots.
* Removed individual load combo plots from member plots when an envelope plot is requested. They cluttered the plots without adding much value.

2.4.1
* Fixed a bug where enveloped results did not work if both tagged and untagged combos were in a model.

2.4.0
* Member `max` and `min` methods now return governing load combination along with the member max/min forces.
* Bug fix: Quadrilateral element displacements had corners swapped during VTK visualization. This was a relic from the old MITC4 formulation that has been corrected.

v2.3.0
* Added enveloping to member diagrams. Set `combo_name` to a list of combo tags and the member diagram will show an envelope of all the combos that have any of those tags.
* Bug fix: Added shear wall and mat foundation load cases to `FEModel3D.load_cases()`. The list of load cases was sometimes incomplete if these meshes had not yet been generated.
* Added bending moment end releases to visualizations.
* Bug fix for shear walls with flanges having an origin with their origin at Y != 0.
* Rectangular meshes now filter out user defined control points that erroneously lie outside their boudaries.

v2.2.1
* Normalized member force diagrams across the entire model for visual clarity.
* Made mesh auto-regeneration smarter and more efficient, targeting only meshes that have been altered since the last run.
* Added `ShearWall` mesh auto-regeneration. Whenever a model is solved any old or outdated `ShearWall` meshes are automatically removed and replaced by a rebuild.
* Optimized auto-calculated annotation sizing: The new automatic annotation size calculation feature now uses vectorized NumPy operations and caching for efficient rendering of large models with hundreds or thousands of elements.
* Adjusted member diagram label offsets for clarity.

v2.2.0
* Added member diagrams feature for easy visualization of shear, moment, axial, and torsion diagrams along members.
* Updated documentation for rendering.

v2.1.0
* Major speed boost and leaner memory usage: the global stiffness/mass assembly plus the nodal load and fixed-end reaction builders now use block-based vectorized writes instead of Python loops, which keeps data in contiguous NumPy buffers rather than thousands of temporary Python objects. The dense solver sees ~15-25% faster `Ke`/`M` builds in our targeted benchmarks, while sparse solver runs see ~30% faster stiffness assembly in our benchmarks.
* Meshes can now be regenerated with the `FEModel3D.meshes[mesh_name].generate()` command. This command removes the old mesh and replaces it with an updated one. The mesh will not remove nodes needed by other elements outside the mesh. Note that any loads applied to the old mesh will be lost when its elements and nodes are deleted. This makes meshes truly parametric.
* Added `FEModel3D.delete_mesh()` to help deleting old meshes properly.
* Renderers now automatically set the annotation size as 5% of the minimum distance between nodes. You still have the option of overiding this by setting the annotation size manually.
* Added load case/combo identification to VTK rendering.
* Dropped support for Python version 3.10, which is not compatible with Numpy 2.4.
* Removed unecessary checks for Scipy. Scipy has been a required dependency for some time now.
* Cleaned up whitespace to conform to PEP8 style guide.

v2.0.3
* Numpy >= 2.4 is now a requirement. This ensures the VTK renderer will handle plate results arrays properly.
* `pip` now installs dependencies during build testing. Pynite's testing suite now runs against the correct version of each dependency.

v2.0.2
* Added docstrings to the VTK `Renderer` class to help the user.
* Enforced use of properties instead of attributes in the VTK `Renderer` and added docstrings to properties help the user make decisions.
* Removed the VTK `Renderer`'s properties that began with "set_". These were redundant and caused confusion. The prefix "set_" is no longer used to access or set any of the `Renderer`'s properties.
* Made the VTK `Renderer` compatible with the latest version of `numpy`.

v2.0.1
* Pynite no longer struggles rendering load cases and combinations when no loads are present. This is especially helpful for rendering modal load combinations, which don't have loads (only masses).
* The pyvista plotter's "X" button now works just like pressing "q". This was an annoying pyvista-ism that led to error messages when closing the window with the "X" button.

v2.0.0
* Added modal analysis. You can now find the natural frequencies and mode shapes of frame-type structures (plates not yet supported). A special thanks to @boustrephon for heading up this feature.
* Dropping support for python < 3.10.

v1.6.2
* Added helper method to `FEModel3D` for mat foundations.

v1.6.1
* Added mesh control for mat foundations.
* Added soil pressure calculatiosn for mat foundations.
* Added docstrings for mat foundations.
* Mat foundations should still be considered a "beta" feature until further testing and development is complete.

v1.6.0
* Added mat foundations to `Pynite`. This is still a "beta" feature. Mat foundations are functional, but they are still fairly basic and are largely untested. They don't yet report soil pressures, or allow for you to set effective strip widths. They do support point loads applied to the mat, and they automatically assign soil springs when you supply a subgrade modulus of reaction. Use at your own risk.
* Improved speed for descritizing models with many physical members.
* Adjusted a few display colors for the VTK Renderer's 'print' theme in an effort to make more printer friendly visualizations.
* Added more tests to expand code coverage of visualization.
* Major improvements to documentation program wide.

v1.5.0
* Extended max/min enveloping to plate/quad meshes. Now you can quickly check the max/min mesh forces accross multiple load combinations in one simple command by passing a list of `combo_tags` to the functions.
* Added max/min enveloping to torsion.
* Refactored shear walls to be more `Pynite`-esque. They work similar to other items in `Pynite` now within the `FEModel3D` class, rather than being a stand-alone type of model. Multiple shear walls can be in one model now, and they can be defined parallel to any major global plane and originating at any position. They are much more user-friendly than they were before.
* Fixed an error in member rotations that has persisted since v1.0.0. Rotations about the member's local x-axis were not being applied correctly. They are now applied using the Rodrigues formula.
* Changed the way $P-\delta$ member internal deflections are calculated. Before the program would iterate, sometimes without a solution. Now a closed-form solution for $P-\delta$ member internal deflections is used. This should speed up deflection calculations for members, and be more robust.

v1.4.0
* Added the ability to check across multiple combinations for max/min member force and deflection results using combo tags. Simply substitute a list of combo tags to the functions instead of a load combination name and the functions will envelope results across any combinations having the given tags. No more searching all combinations manually!
* Improved the efficiency of member max/min result functions by removing redundant segmentation routine calls.
* Set the Y-axis to vertical for 3D rendering in Pyvista. This allows the "isometric" button to display the model in the correct orientation in Jupyter.
* Continued working toward pushover analysis. Development of this feature has been slower than anticipated. Some major hurdles have been overcome, but the code for this feature is still largely experimental, and may be so for sometime.

v1.3.1
* Reverted to an older Pynite convention for comparing boolean operators. Users who used `1` and `0` for boolean inputs in methods instead of `True` and `False` were experiencing issues. This change allows for multiple ways for users to input booleans.

v1.3.0
* Fixed shear wall thickness issues. The new `ShearWall` feature was not applying the wall thickness correctly. This has been fixed.
* Fixed a bug in reaction calculations for positive nodal springs. Only reactions for positive springs (e.g. tension-only) were affected.
* Refactored `AxialDeflection` to `axial_deflection` to be consistent with the rest of the code.
* Fixed a bug in reporting axial deflection arrays. The program was throwing exceptions when axial deflection array results were requested.
* Fixed a bug preventing reports from generating.
* Added support for html reporting, and better error messages for getting `pdfkit` and `wkhtmltopdf` setup for reporting.

v1.2.0
* Added the ability to apply loads in steps in the `FEModel3D.analyze` method via the new `num_steps` keyword argument. `num_steps` defaults to 1, but if a higher number is used the load will be split into the specified number of steps and be applied incrementally. This can be very helpful when dealing with complex tension/compression-only scenarios that otherwise may have had trouble converging. Consider using 10 to 20 load steps when dealing with complex T/C-only models. The ability to perform step-wise analysis better approximates nonlinear load-displacement curves and sets `Pynite` up for future nonlinear analysis features.
* Added P-&Delta; effects to vectorized results. Prior to this fix, member end forces and internal forces were being calculated correctly, but the P-&Delta; flag was not triggered in the methods that used vectorized results. Moment plots and moment arrays were the only items that were affected. Spot checking moments, and checking max/min moments were not affected.

v1.1.2
* Corrected a long-standing issue transforming quad local bending and membrane stresses to global coordinates. This did not affect quad local stress results. Only if you were converting the results to global coordinates would the issue arise.
* Array results no longer include extra points at discontinuities. This was affecting some users who were using array results. Note that without the extra points, you may need to use a larger number of points to identify max/min values at discontinuities.
* Added axial stiffness adjustments to P-&Delta; analysis. P-&Delta; effects primarily affect bending stiffness, but axial stiffness is affected too. While these axial stiffness adjustments are often negligible, they can be important in some cases. `Pynite` now considers axial stiffness adjustments when running P-&Delta; analysis.
* Greatly simplified code for P-&Delta; analysis. P-&Delta; analysis should converge quicker with fewer unnecessary iterations. `Pynite` was not taking full advantage of the fact that the geometric stiffness matrix eliminates the need to iterate when solving for P-&Delta; effects. Extra solutions were being run for no reason.
* Cleaned up many "code smells".

v1.1.1
* Bug fix for member array results. Exceptions were being thrown in some cases.
* Simplified code for array functions by removing redundant algorithms.

v1.1.0
* Added a `VTKWriter` class to allow for easy exporting to `Paraview`.
* Improved type hints for a simpler user experience.
* Fixed a bug in the pdf reports. Load combos were not being sent to the report template, which was preventing any load results from being displayed in the report.
* Simplified code for vector extraction of member segment results, and improved results reporting at load discontinuities along beams. Two results values are possible at mathematical discontinues, and only one was being reported. Now both are reported. This issue was only noticable if array results along a member were requested at large intervals rather than small intervals.
* Bug fix for array results format for physical members. This only affected users who used the array results functions.

v1.0.1
* Changes to testing code coverage less than 2% no longer trigger build failure.
* Code cleanup: removed `DKMQ.py` from the repository that was no longer in use. The code for the DKMQ element now lives in `Quad3D.py` instead.
* Frustrum meshes generated about the global X and Z axes are now being generated correctly.
* Fixed a bug that was not letting plate contours render for `VTK` users using load combinations other than 'Combo 1'. This bug was introduced recently when the option for global stress results was added. Global stress results for `VTK` rendering are still not supported yet. Users are urged to switch to using `pyvista` rendering instead as `VTK` rendering is on its way out of `Pynite` and may be only minimally maintained going forward.

v1.0.0
* v1.0 is here! I feel the program is stable enough and has been around long enough to be battle tested and to call it v1.0.
* Important!!! - Changed all calls from `PyNite` to `Pynite` this matches the logo, and made more sense. I'm not sure why I ever capitalized that N to begin with, but going forward from v1.0, `Pynite` has a lowercase n. I've been wanting to make this change as part of the v1.0 release.
* Added a new `ShearWall` class that assists you in constructing and analyzing shear walls. This tool automatically detects piers and coupling beams, and finds the forces inside them and calculates their ascpect ratios, which can be handy for seismic design. It reports stiffness of multi-story shear walls at each story to help with rigid diaphragm analysis. It allows for modeling walls with openings, steps, and partial depth diaphragm loading.
* `vtk` and `pyvista` are now optional dependencies. This change streamlines installation for users who don't rely on `Pynite's` built-in visualization tools. From now on, `Pynite` should be installed using `$ pip install PyNiteFEA[all]` for most users.
* `Pynite` no longer uses auxiliary nodes to define member cross-section rotation. You can now directly specify the rotation (in degrees) when you define a member using the `rotation` argument.
