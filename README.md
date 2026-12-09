# Planet X | The Search for Planet Nine

**Adrian Dunkley · 3 December 2026 study**

*An AI-Agent Evidence Pool over Orbital Clustering, Ephemeris and Survey Constraints*

The strongest part of the study’s modelled sky distribution falls in Taurus, near Aldebaran and the Hyades, for 3 January 2027. That region assumes Planet Nine exists and follows the class of orbits modelled by Brown and Batygin. The same study found that five objects added to the sample since 2021 gave little support to the original clustering direction. [Read the study](https://climatephysicsai.com/papers/planet-nine/paper/).

![Excerpt from the ClimatePhysicsAI tour showing the modelled Planet Nine search region in Taurus](assets/planet-nine-taurus.gif)

*The shaded box shows the model’s highest-density sky band across its 68% distance interval. The pink marker illustrates one possible orbit. [Watch the live 3D tour](https://climatephysicsai.com/papers/planet-nine/).*

Visualisation by Adrian Dunkley for ClimatePhysicsAI. The excerpt uses Solar System Scope’s Milky Way texture ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) and the Hipparcos and Tycho star catalogues via [d3-celestial](https://github.com/ofrohn/d3-celestial). [Texture source](https://www.solarsystemscope.com/textures/).

## Research questions

1. If Planet Nine exists, where would the published orbit model place it after accounting for survey searches and planetary-ranging constraints?
2. Do the distant trans-Neptunian objects added since 2021 align with the clustering direction estimated from the original sample?

“Planet X” is the repository name. The location shown here is for the Brown–Batygin Planet Nine hypothesis. The paper assesses the separate Siraj Planet X and Lykawka Planet X2 proposals in its comparison of alternatives.

## Data and methods

| Step | What the study did |
| --- | --- |
| Build the sample | Filtered the 3 December 2026 JPL Small-Body Database snapshot and retrieved barycentric elements from JPL Horizons. Of 111 initial objects, 52 passed the orbit-quality criteria. Sixteen passed the narrower 2021 selection. |
| Test clustering | Recomputed circular statistics at several sample cutoffs. Scored five additions against the direction estimated from the original eleven objects. |
| Update the orbit distribution | Reweighted the Caltech reference population using non-detections from ZTF, the Dark Energy Survey and Pan-STARRS1, a simplified INPOP19a tidal constraint, and a clustering term based on the added objects. |
| Check the dynamics | Compared secular calculations with reduced N-body runs and assessed resonance, solar reflex motion and proposed alternative planets. Separate AI agent instances replicated selected quantities and reviewed the draft. |

[Dunkley study, sections 2–3](https://climatephysicsai.com/papers/planet-nine/paper/) · [JPL Small-Body Database and Horizons](https://ssd-api.jpl.nasa.gov/) · [Brown & Batygin (2021)](https://arxiv.org/abs/2108.09868) · [Caltech reference population V3](https://doi.org/10.22002/8fjad-x7y61) · [INPOP19a analysis](https://doi.org/10.1051/0004-6361/202037919).

## Main results

| Output | Study estimate |
| --- | --- |
| Highest-density part of the sky, 3 January 2027 | Taurus, right ascension 3h20m to 4h56m and declination +6° to +18°. The map has two almost equally high peaks. |
| Wider 68% region in the sky | 1,527 square degrees across a band from Cetus through Taurus to Gemini. |
| Distance from the Sun | Median 720 AU, with a 68% interval of 570–981 AU. |
| Orbital shape and tilt | Median semimajor axis 592 AU, eccentricity 0.38 and inclination 17°. |
| Mass and orbital period | Median 7.0 Earth masses and 14,400 years. The 68% intervals are 5.1–9.8 Earth masses and 10,400–21,100 years. |
| Change in apparent position over the study month | About two arcminutes, driven mainly by Earth’s motion. |

The Rayleigh p-value rose from 0.0059 for the original eleven objects to 0.014 for all sixteen, and to 0.069 for eighteen under looser orbit-quality cuts. The five additions had an out-of-sample p-value of 0.54 when tested against the original direction. The small sample limits what this comparison can establish. [Study results and figures](https://climatephysicsai.com/papers/planet-nine/paper/).

[View the study’s sky-density map and credible contours](assets/planet-nine-sky-density.png).

## Limits and follow-up

The sky map is conditional on the Brown–Batygin orbit model and the study’s treatment of the ephemeris constraint as direction-independent. The clustering tests lack a survey-selection correction. The survey flags reflect the searches included in the Caltech reference population, and the reduced N-body model omits Neptune. A follow-up could model the selection of each survey and retest clustering as distant objects receive better orbital measurements. Confirmation of a planet would require repeat observations of a moving object consistent with the same orbit. [Study discussion and limitations](https://climatephysicsai.com/papers/planet-nine/paper/).

## Archival follow-up

We scanned 51 calibrated Pan-STARRS1 and ZTF exposures along one representative orbit, recalculating the apparent position for each observation date. No signal repeated above the detection threshold. The deepest local measurement was about r = 22.54 at 5σ, leaving little sensitivity to the representative model at a trial r magnitude of 23.4. [Read the imaging supplement](https://climatephysicsai.com/papers/planet-nine/imaging/) · [Inspect the exposure manifest and measurements](imaging/).

## Paper, animation and materials

- [Read the full paper online](https://climatephysicsai.com/papers/planet-nine/paper/) or [open the paper PDF](https://climatephysicsai.com/papers/planet-nine/assets/planet-nine-agent-evidence-pool.pdf).
- [Open the interactive Solar System tour](https://climatephysicsai.com/papers/planet-nine/) for the three-dimensional search-region view.
- [Open the research companion](https://climatephysicsai.com/papers/planet-nine/research/) for the recorded animations, related manuscripts and saved ephemeris files.
- [Open the study archive in Drive](https://drive.google.com/drive/folders/1TIM1tT9djQA2iwkR9CNLHD3x0bJ1SPLC) or [download the dated study ZIP](https://drive.google.com/file/d/17QN34w7cmxne7VNcUWJUL1N-AMF8Qk1F/view) for Python scripts, the frozen inputs, figures, control checks and LaTeX source. Drive applies its usual access permissions.
