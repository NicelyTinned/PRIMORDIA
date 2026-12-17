# PRIMORDIA v3 — genome-driven microbial evolution sandbox

PRIMORDIA v3 is an expanded, spatially explicit artificial-life simulation for tiny-engine. Its main design change is that cell capabilities are determined by each cell's inherited gene repertoire and expressed protein abundance. Cells no longer begin with every accessory pathway. The simulation remains a coarse-grained educational sandbox, not a validated biochemical model.

## Run it

From the project root:

```sh
cargo run -- --game game
```

For a headless smoke run:

```sh
cargo run -- --game game --headless --frames 120 --size 960x540
```

The existing Rust runtime and `lua/` engine modules are preserved. The simulation lives in `game/main.luau` and uses the engine's `gfx`, `input`, `time`, and `engine` APIs.

## Worlds and controls

- **Start from scratch** creates an abiotic environment. Use SEED to introduce a founder.
- **Seed an asexual cell** creates one founder with an essential housekeeping backbone and a randomized accessory genome.
- **Rich microbial soup** starts with eight founders in a resource-rich setting. Each founder has a different accessory repertoire and regulatory state.
- **Sulfur-rich vent world** creates a warmer, lower-oxygen environment with more reduced sulfur, hydrogen, and methane.
- Tap/click a cell with SELECT to inspect it. Drag empty world space to pan. Pinch to zoom on touch screens; use the mouse wheel on desktop.
- SEED places a founder at the selected world location. NUTRI injects a local pulse of nutrients and potential electron donors.
- Chemical overlay selectors are paginated. The chemistry inspector is also paginated so all fields can be inspected.
- Pause, resume, step, and change simulation speed with the left controls. `SPACE` pauses; number keys `1`–`5` select time scales; `S`, `B`, and `N` select SELECT, SEED, and NUTRI; `E` cycles overlays; `Q` turns the overlay off; `TAB` cycles inspector tabs; `ESC` returns to the world menu.

## World and chemistry

The world is 4,608 × 3,456 simulation units, represented by a 48 × 36 grid. The 29 diffusing fields are:

1. Glucose
2. Oxygen
3. Nitrate
4. Phosphate
5. Sulfate
6. Iron
7. Ammonium
8. Carbon dioxide
9. Water
10. Potassium
11. Magnesium
12. Calcium
13. Zinc / trace metals
14. Bicarbonate
15. Sulfide
16. Lactate
17. Acetate
18. Pyruvate
19. Free amino acids
20. Fatty acids
21. Nitrite
22. Urea
23. Reactive oxygen proxy
24. Quorum signal
25. Bacteriocin-like competitive signal
26. Siderophore
27. Extracellular DNA fragments
28. Hydrogen
29. Methane

Fields have different diffusion coefficients, spatial source patches, uptake rates, and decay rates. Local source regions create gradients rather than a globally uniform nutrient bath. The temperature and salinity setting also vary the stress experienced by cells.

## Genome architecture and regulation

Founder genomes contain a shared set of essential housekeeping functions, including DNA replication, repair, transcription, translation, membrane maintenance, glycolysis, division, protein folding, and several basic nutrient transporters. Each founder then receives a random subset of accessory genes from a larger catalog. Accessory modules include oxygen respiration, motility and chemotaxis, bicarbonate use, sulfur and nitrate respiration, hydrogen oxidation, methane oxidation, stress defenses, siderophore production, quorum signaling, interference compounds, DNA competence, and conjugation.

Genes carry explicit noncoding promoter and operator DNA segments alongside their coding sequence. The promoter region is scored against a simple bacterial -35/-10 consensus proxy; the operator sequence seeds inherited sensor threshold, Hill-response, repression/activation, and operator-strength settings. Expression responds gradually to local chemistry and cell state. A simple transcript pool and protein-abundance pool are updated over time, so an encoded capability can be present but weakly expressed or low in abundance. Protein-derived trait scores are weighted by stability, sequence-derived catalytic proxies, promoter activity, and protein amount.

Only the coding sequence is translated using the standard 64-codon genetic code; promoter and operator segments are retained as noncoding DNA. Mutations can change amino-acid sequences and therefore alter protein descriptors and trait strength. Mutations in promoter/operator DNA can change expression strength, sensor thresholds, operator strength, and regulatory mode. Replication can also create gene duplications or deletions. The mutation rate is deliberately accelerated compared with real microbial mutation rates so evolution is visible during play.

## Protein model

Each translated gene product receives heuristic descriptors: length, estimated molecular mass, hydrophobic fraction, net charge, approximate isoelectric point, aromaticity, aliphatic index, mean hydropathy, instability proxy, fold class, and a catalytic-residue proxy. The inspector shows expression, mRNA abundance, protein abundance, and selected sequence properties.

These are sequence-derived game statistics. The project does not predict a real three-dimensional protein structure, enzyme active-site geometry, or experimentally measured catalytic rate.

## Metabolism and cell physiology

Resource uptake uses transporter-dependent rates and Michaelis–Menten-like saturation curves. A cell without a transporter has only a small passive uptake term for that nutrient. Assimilation contributes to intracellular carbon, nitrogen, phosphorus, sulfur, iron, water, ion, amino-acid, and lipid stores.

Energy metabolism distinguishes glycolytic flux, fermentation, oxygen-dependent respiration, nitrate respiration, sulfate respiration, and simplified use of sulfide, hydrogen, and methane. The cell state includes ATP-like energy and ADP pools, NADH/NAD+ balance, proton-gradient potential, intracellular pH, reactive oxygen burden, protein damage, DNA integrity, ribosome capacity, and membrane integrity. The numerical yields and stoichiometry are normalized approximations.

Cells release carbon dioxide and fermentation by-products. They can also produce quorum signals, siderophores when iron is scarce, and bacteriocin-like competitive compounds. These signals diffuse and decay. Susceptibility to interference compounds depends on an encoded resistance trait; producing a compound does not automatically provide immunity.

## Cell cycle, reproduction, and evolution

Asexual division is a multi-stage process. Cells must grow, maintain sufficient energy and nutrients, replicate their DNA, and assemble a septum using expressed replication and division machinery. At division, biomass, energy, metabolites, and physiological state are partitioned between parent and daughter.

Point mutations, regulatory mutations, gene duplications, and gene deletions accumulate across generations. Cells that lyse release extracellular DNA fragments. Naturally competent cells can acquire nearby genes by transformation, while cells with conjugation machinery can transfer accessory genes to nearby competent recipients. Horizontal transfer is probabilistic and spatially limited. The population is capped at 900 cells to keep the simulation responsive.

## Model limits and interpretation

PRIMORDIA is a coarse-grained artificial-life model. It is not a molecular dynamics engine, not a complete cell model, and not calibrated to a particular organism. Concentrations are normalized units; reaction stoichiometry and redox bookkeeping are incomplete; the environment uses a discretized field grid; pH, membrane potential, protein function, temperature tolerance, and osmotic stress are proxies. The gene-role catalog supplies coarse functional annotations, while sequence variation modulates protein quality rather than deriving all biological function from nucleotide sequence alone.

The main goal is to produce understandable feedback loops and observable evolutionary dynamics: metabolic trade-offs, nutrient limitation, niche differences, variable gene repertoires, expression changes, cell-cycle constraints, competition, cross-feeding, and horizontal gene transfer. Do not use the simulated values to infer real biochemical rates, protein function, or organism viability.

## v3 additions over v2

- Variable accessory genomes instead of a fixed complete gene catalog in every founder.
- Actual noncoding promoter/operator DNA segments, inherited sequence-derived regulatory settings, and sensor-driven gene regulation.
- Dynamic mRNA and protein-abundance pools.
- Protein abundance and sequence-derived catalytic proxies feed into cell traits.
- Transporter-limited nutrient uptake with saturating kinetics.
- ATP/ADP, NADH/NAD+, and proton-gradient proxy pools.
- Distinct nitrate and sulfate respiratory pathways.
- Temperature and salinity stress.
- Separate DNA replication and septum-assembly checkpoints.
- Quorum signaling, siderophore release, competitive interference, extracellular DNA, transformation, and contact-limited conjugation.
- Expanded chemistry from 23 to 29 fields, with paginated overlay and inspector interfaces.
