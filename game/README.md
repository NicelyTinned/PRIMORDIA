# PRIMORDIA v8 — game folder only

PRIMORDIA v8 is a systems-level artificial-life sandbox built for the existing tiny-engine runtime. This archive contains **only `game/`**. It does not contain or replace the engine/runtime.

## Install

1. Extract this archive.
2. Replace the project's existing `game/` directory with the included `game/` directory.
3. Leave the engine/runtime files unchanged.
4. Launch the project using the same method as previous PRIMORDIA versions.

Entry point: `game/main.luau`. Module paths are relative to the game root, for example `require("cell/organelles")`.

## v8 additions

### 1. Endosymbiosis and mitochondrion-like organelles

A predatory cell can rarely internalize an aerobic prey cell without digesting it. Establishment requires a compatible host phenotype and an aerobic prey phenotype; most engulfment events still end in digestion.

Successful partnerships progress through:

- **Endosymbiont:** a captured bacterial lineage remains viable inside the host.
- **Proto-organelle:** host retention and protein-import traits support increasing integration.
- **Mitochondrion-like organelle:** the symbiont contributes a matrix reaction chain, redox carriers and an oxygen-linked proton gradient to host ATP production.

As integration proceeds, the symbiont genome can undergo reduction. Selected mitochondrial-like genes can be transferred into the host genome through the same gene-acquisition path used by the wider simulation. Organelle copy number increases, and copies are partitioned during host division. Failed partnerships lose integrity and are recycled as biomass.

The internal record retains the source species and generation, integration stage, genome size, integrity, copy number, transfers and symbiont metabolic traits. The **ORG** inspector tab reports these values. Microscope mode draws the internal symbiont/mitochondrion-like structures.

This is an evolutionary teaching model inspired by endosymbiotic theory. It is not a literal simulation of the historical origin of mitochondria, and the transition is probabilistic rather than guaranteed.

### 2. Transcription-factor / operator network

- A gene annotated by sequence inference as a transcription-regulator candidate can bind operator-like motifs in other genes.
- Binding affinity is estimated from a coding-DNA/operator motif comparison.
- Activating or repressing effects are encoded by operator composition.
- Occupancy changes over time and multiplies the existing environmental sensor/promoter signal.
- Networks are compiled only when the genome revision changes, not rebuilt every simulation tick.

This is a compact heuristic gene-regulatory network, not a full transcription-factor structure or chromatin simulation.

### 3. Translation and tRNA charging

- Twenty amino-acid-specific charged tRNA pools.
- Charging depends on amino-acid reserves, magnesium, ATP availability and inferred tRNA-charging activity.
- Translation elongation is limited by the amino-acid composition of each encoded protein, charged-tRNA fraction and active ribosome availability.
- Ribosome occupancy and elongation load feed into the ER/proteostasis model.

The codon/tRNA model is aggregate and uses normalized game units. It does not simulate individual ribosomes moving along codons.

### 4. Cell-cycle checkpoints

Cells track G1, S, G2 and M-like phases. Replication and septum progress are gated by cell size, nutrient/precursor availability, ATP, membrane mass, DNA integrity and stress. Checkpoint arrest is visible in the ORG inspector tab.

The exact phase sequence remains a simplified blend of microbial chromosome replication and eukaryotic-style checkpoint concepts. It should not be read as one organism's literal cell cycle.

### 5. Membrane physiology

A second membrane model now handles physiological behavior separately from the visual deformable cortex:

- Homeoviscous adaptation shifts saturated/unsaturated lipid fractions with temperature.
- Membrane fluidity and permeability respond to lipid composition and damage.
- Potassium/calcium leakage and ATP-dependent ion pumping alter cytosolic ion stores and membrane potential.
- Osmotic balance changes water flux and membrane stress.
- Lipid reserve is consumed by membrane maintenance/remodelling and partitioned during division.

All concentrations are normalized simulation values, not molar quantities.

### 6. Intracellular compartments and recycling

- **Endoplasmic-reticulum proxy:** folding load, capacity and unfolded-protein response.
- **Golgi/vesicle-traffic proxy:** a trafficking rate and vesicle pool gated by membrane and organelle-import traits.
- **Peroxisome proxy:** ROS detoxification with a NADPH cost.
- **Lysosome/phagolysosome proxy:** acidification and maturation of food vacuoles; digestive flux depends on pH, maturation and enzyme abundance.
- **Autophagy proxy:** damaged protein is recycled into amino-acid reserves at an ATP cost.

The compartments are phenotype-gated abstractions. Many bacterial cells do not possess eukaryotic ER, Golgi, lysosomes or mitochondria; those structures only emerge as explicit model compartments or organelles when the cell's simulated phenotype supports them.

## Other retained v7 systems

- Deformable 32-node membrane/cortex rendering and microscope view.
- Gene-gated phagotrophy and prey escape.
- Species clustering, stable colors, ranked species list and lineage metadata.
- Biofilm EPS and adhesion.
- 38 extracellular chemical fields and an intracellular reaction graph.
- Spatial hashing, viewport culling, zoom-level-of-detail rendering and cooperative coroutine scheduling.

## Controls

- **SELECT** then tap a cell to inspect it.
- **SEED** then tap the world to add a founder.
- **NUTRI** then tap the world to inject resources.
- **SPC** opens the species registry.
- **ORG** shows organelles, endosymbionts, genome-transfer events, cell-cycle checkpoints, translation charging and membrane fluidity/permeability.
- Select a cell and press **M** to open the microscope.
- `TAB` cycles inspector tabs. `SPACE` pauses. Mouse wheel/touch pinch zoom; drag pans the active view.

The predator-prey ecosystem preset starts a phagotrophic founder with symbiosis-retention, organelle-import, organelle-division and phagosome-maturation machinery. This makes the endosymbiosis pathway testable without making it guaranteed.

## Performance design

- Simulation systems operate on bounded arrays and per-cell reusable state.
- Regulatory networks compile on genome change rather than every tick.
- Translation uses fixed-size 20-entry tRNA pools.
- Organelle gene-transfer queues are reused and cleared in place.
- Spatial hashing and viewport culling remain active.
- Coroutine scheduling is cooperative time-slicing, **not multithreading**. A coroutine can yield between bounded simulation chunks but cannot use additional CPU cores.

## Scientific scope and limitations

PRIMORDIA is a procedural educational artificial-life model, not a whole-cell digital twin. It does not reproduce all real cellular biology and cannot be “as complex as real biology” in a lightweight Luau game. Protein function remains motif/pocket heuristic inference rather than 3D folding; reaction stoichiometry and elemental conservation are simplified; membranes are continuum proxies; organelle energetics and endosymbiotic gene transfer use normalized rates; species are phenotype clusters; and the microscope is schematic rather than molecularly exact.

The v8 additions increase causal coupling between genome, expression, translation, compartments, physiology, metabolism, reproduction and ecology. They should be interpreted as biologically inspired mechanisms, not validated biochemical predictions.

## Validation status

The package is structurally checked for module references, catalog sizes, required engine files being absent, delimiter balance and ZIP integrity. This workspace does not contain the tiny-engine Cargo/Luau toolchain, so a real compile and in-engine runtime test could not be performed here. Please treat the archive as statically checked, not runtime-certified.
