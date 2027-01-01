# Frontend research

What was actually inspected (browser, computed styles) is marked **seen**; what comes from a published
case study or page text is marked **reported**. Nothing here is copied; these inform principles.

## Real products and sites

| Site | Finding | Basis |
|---|---|---|
| XtalPi (xtalpi.com) | Near-black navy ground (`rgb(0,0,28)`), 85 px hero headline in a single humanist sans (HarmonyOS Sans), a radial dot-matrix starburst as the hero image, large numbered section markers (01, 02), utility bar plus two-level mega-menu, video lightboxes. Science is shown as abstract particle geometry, not literal molecules. | seen |
| TandemAI (tandemai.com) | Saturated blue-to-navy gradient hero carrying translucent molecular surfaces with ball-and-stick inside; white body sections; 60 px light-weight headline with italic for the Latin term *in silico*; pill buttons; a pipeline diagram as a stacked-lane chart; FAQ accordion. A product ("TandemViz") is shown as a 3D viewer feature. | seen |
| Roswell Biotechnologies (FIFTYSEVEN case) | Restrained identity: soft grey grounds, a blue gradient used as the focal point, orange only for small key phrases, a monospace (IBM Plex Mono) for technical data, Helvetica-class display type. Centrepiece is an in-house 3D animation; long scroll sequences move through scale (biological, nano, macro); scroll-triggered assembly of the device step by step. | reported |
| ChemPartner (Wizardly case) | One accent green used sparingly (active states, key numbers, calls to action); statistics set heavier so they register first; the homepage centres a seven-phase discovery roadmap as the main navigation device; hover modules reveal detail without leaving the page. | reported |
| BIOVIA Discovery Studio | The reference for professional molecular software: dockable panels, hierarchy tree plus data table plus 3D view, surfaces and isosurfaces, 2D depictions inside tables, Ramachandran plots, heat maps and histograms. Density is high, hierarchy is by panel. | reported |

## Principles drawn from them
1. **Science is the hero image.** Every strong site makes one scientific object (a chip, a surface, a field of
   particles) the visual centre and keeps everything else quiet.
2. **One accent, used for meaning.** Colour marks state or key numbers, not decoration.
3. **Scale as a storytelling axis.** Scroll moves from organism to protein to atom; the camera, not the layout, changes.
4. **The pipeline is the navigation.** Discovery phases laid out as a roadmap double as page structure.
5. **Technical data gets its own voice**: monospace or tabular figures, distinct from headlines.
6. **Professional tools are panelled**: tree + table + viewer, linked selection.

## Techniques (general practice; library capabilities, not fetched sources)
* Scroll choreography: GSAP ScrollTrigger (pinning, scrub), Lenis-style inertial smooth scroll, CSS scroll-driven
  animations (`animation-timeline: view()`), IntersectionObserver reveals.
* 3D: Three.js (instanced atoms for cheap rendering), pause the render loop off-screen, cap pixel ratio, WebGL
  fallbacks; 3Dmol.js for ready-made molecular styles.
* Transitions: the View Transitions API for shared-element morphs between pages; FLIP animations otherwise.
* Type motion: masked line reveals, per-word stagger on a headline only; numbers counted up only for real metrics.
* Accessibility and cost: `prefers-reduced-motion` switches to static states; one WebGL context per page.

## Constraints that shape the prototypes
Ryzen 7 / RTX 4060 laptop, 16 GB RAM: one canvas at a time, instanced meshes, `devicePixelRatio` capped at 2,
render loop stopped when hidden. Scientific integrity rules in `docs/DISCOVERY.md` apply to every concept:
conformers are not poses, predictions carry uncertainty, "not found" is not "novel".
