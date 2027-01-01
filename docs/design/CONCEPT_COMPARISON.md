# Five frontend concepts: comparison

Design previews only. The production Streamlit app is unchanged. All five read the same real exported data (`frontend/concepts/shared/data.js`, from `scripts/export_concept_data.py`): four validated demo targets, ten candidates each, model metrics, and the Mpro experimental structure.

Run: `cd frontend/concepts && python -m http.server 8700`, then open `http://127.0.0.1:8700/`.

| | 1 Cinematic | 2 Editorial | 3 AI lab | 4 Organic | 5 Experimental |
|---|---|---|---|---|---|
| Ground | Ink / midnight, teal + amber | Bone paper, ink, vermilion | Graphite (paper toggle), violet + lime | Oat, sage, coral, lilac | Near-black, chartreuse, hot red |
| Type | Bricolage Grotesque, Hanken Grotesk, IBM Plex Mono | Fraunces, Instrument Serif, Newsreader, Instrument Sans | Inter Tight, JetBrains Mono, Space Grotesk | Young Serif, DM Sans, DM Mono | Anton, Space Mono, Instrument Sans |
| Navigation | Full-screen morphing menu | Left contents rail + masthead | Icon rail, breadcrumb, Ctrl+K palette | Floating bottom pill | Rotated pipeline index, clip-path wipes |
| Hero | Real Mpro backbone as glowing particles, cursor camera | Giant serif headline + figure with interval | Pipeline diagram lighting up | Breathing translucent 3D molecule on blobs | Viewport-filling kinetic type + morphing particle cloud |
| Discover replay | Particles fall through six gates | Lab notebook writes itself | Node graph with data packets | Plant grows, one question at a time | Split-flap counts, cloud thins |
| Results | Carousel + rotating molecule | Ruled entry list + side-by-side plates | 3 resizable panels, table + similarity network | Pebble cards, range bars | Giant rank numerals, hover-bloom molecule |
| Candidate | Full-bleed 3D, slide-in facts | Article page with specimen plate | 3-pane tool layout | Calm page with "means / does not mean" | Draggable 3D, wrapped text, keyboard mode |
| 3D | One persistent WebGL canvas | One viewer only; mostly 2D figures | One context, instanced | One context at a time | One shared context, scissor rendering |

## Shared integrity rules (all five)
- Conformers are labelled computed shapes, not binding poses. The protein view is the experimental PDB entry with its own ligand.
- Intervals shown with predictions. "Not found" is never called novel.
- Replay is labelled "Replay of a real run". Pasted sequences are only validated client-side; they cannot start a new run in a static prototype.
- Benchmarks and calibration notes are labelled "Design preview"; no invented predictions.
- Reduced-motion supported; mobile layouts checked at 390 px.

## Trade-offs
1. Strongest wow and storytelling; heaviest GPU use; dark-only.
2. Most credible for scientists and best for reading; least 3D; charts scroll sideways on phones.
3. Best for repeat expert use and comparing; densest; most like existing tools.
4. Most approachable; furthest from the usual drug-discovery look; fewest dense data views.
5. Most memorable; riskiest for usability; a Plain view toggle keeps all information readable.

## Known gaps (prototype level)
Fonts load from Google Fonts (fallbacks offline). Software-GPU headless checks only, so real frame rates are untested. Touch gestures were not tested in a real browser.

## Production note
Feature preservation list: `FEATURE_AUDIT.md`. The production architecture (stay on Streamlit vs a React front end over a Python API) will be decided after you choose a concept.
