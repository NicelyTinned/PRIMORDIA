--!strict
-- PRIMORDIA: a procedural, genome-driven microbial ecosystem for tiny-engine.
-- The chemistry is a coarse-grained field model; genes/proteins are procedural.

engine.config({
    title = "PRIMORDIA v3 | cellular evolution lab",
    width = 1280,
    height = 800,
    resolution = { 960, 600 },
    scale_mode = "fit",
    filter = "linear",
    fixed_dt = 1 / 60,
    bars = 0x070d18ff,
})

local WORLD_W = 4608
local WORLD_H = 3456
local TILE = 96
local COLS = WORLD_W // TILE
local ROWS = WORLD_H // TILE
local FIELD_COUNT = COLS * ROWS
local MAX_CELLS = 900
local SIM_STEP = 0.25
local DIFFUSE_STEP = 0.70
local PI = math.pi

local FIELDS = {
    { name = "GLUCOSE", formula = "C6H12O6", base = 16, diffusion = 0.11, color = 0xffb34aff, short = "GLU" },
    { name = "OXYGEN", formula = "O2", base = 72, diffusion = 0.18, color = 0x64d9ffff, short = "O2" },
    { name = "NITRATE", formula = "NO3-", base = 33, diffusion = 0.14, color = 0x77e6a1ff, short = "NO3" },
    { name = "PHOSPHATE", formula = "PO4---", base = 25, diffusion = 0.10, color = 0xbaa2ffff, short = "PO4" },
    { name = "SULFATE", formula = "SO4--", base = 28, diffusion = 0.12, color = 0xffdc72ff, short = "SO4" },
    { name = "IRON", formula = "Fe2+/Fe3+", base = 19, diffusion = 0.07, color = 0xff8b76ff, short = "Fe" },
    { name = "AMMONIUM", formula = "NH4+", base = 12, diffusion = 0.09, color = 0xe4a8ffff, short = "NH4" },
    { name = "CARBON DIOXIDE", formula = "CO2", base = 42, diffusion = 0.17, color = 0xa5b9caff, short = "CO2" },
    { name = "WATER", formula = "H2O", base = 91, diffusion = 0.08, color = 0x5597ffff, short = "H2O" },
    { name = "POTASSIUM", formula = "K+", base = 38, diffusion = 0.11, color = 0xffa2caff, short = "K+" },
    { name = "MAGNESIUM", formula = "Mg2+", base = 27, diffusion = 0.09, color = 0xc4a6ffff, short = "Mg" },
    { name = "CALCIUM", formula = "Ca2+", base = 22, diffusion = 0.10, color = 0xff9fc0ff, short = "Ca" },
    { name = "ZINC / TRACE METALS", formula = "Zn2+ / Mn2+", base = 10, diffusion = 0.06, color = 0x8de7c4ff, short = "Zn" },
    { name = "BICARBONATE", formula = "HCO3-", base = 46, diffusion = 0.15, color = 0x85c9e9ff, short = "HCO3" },
    { name = "SULFIDE", formula = "H2S", base = 5, diffusion = 0.12, color = 0xd2d78aff, short = "H2S" },
    { name = "LACTATE", formula = "C3H6O3", base = 3, diffusion = 0.13, color = 0xff8d72ff, short = "LAC" },
    { name = "ACETATE", formula = "CH3COO-", base = 5, diffusion = 0.12, color = 0xe5bd79ff, short = "ACE" },
    { name = "PYRUVATE", formula = "C3H3O3-", base = 2, diffusion = 0.11, color = 0xe5a4a4ff, short = "PYR" },
    { name = "AMINO ACIDS", formula = "NH2-CHR-COOH", base = 4, diffusion = 0.10, color = 0xb3e6a0ff, short = "AA" },
    { name = "FATTY ACIDS", formula = "R-COOH", base = 3, diffusion = 0.08, color = 0xd8c17aff, short = "FA" },
    { name = "NITRITE", formula = "NO2-", base = 2, diffusion = 0.12, color = 0x9ac6e8ff, short = "NO2" },
    { name = "UREA", formula = "CO(NH2)2", base = 2, diffusion = 0.10, color = 0xc4d4a0ff, short = "URE" },
    { name = "REACTIVE OXYGEN", formula = "ROS proxy", base = 1, diffusion = 0.16, color = 0xff7777ff, short = "ROS" },
    { name = "QUORUM SIGNAL", formula = "autoinducer proxy", base = 0.25, diffusion = 0.17, color = 0x9ce8ddff, short = "QS" },
    { name = "BACTERIOCIN-LIKE SIGNAL", formula = "competitive peptide proxy", base = 0, diffusion = 0.11, color = 0xff7190ff, short = "BAC" },
    { name = "SIDEROPHORE", formula = "iron-chelating metabolite proxy", base = 0.35, diffusion = 0.10, color = 0xffbd72ff, short = "SID" },
    { name = "EXTRACELLULAR DNA", formula = "eDNA fragments", base = 0.2, diffusion = 0.07, color = 0xc5a9ffff, short = "eDNA" },
    { name = "HYDROGEN", formula = "H2", base = 8, diffusion = 0.19, color = 0x8bd4ffff, short = "H2" },
    { name = "METHANE", formula = "CH4", base = 4, diffusion = 0.15, color = 0x91b8a2ff, short = "CH4" },
}

local BASES = "TCAG"
local BASE_INDEX = { T = 0, C = 1, A = 2, G = 3 }
-- Standard genetic code in T/C/A/G codon order.
local GENETIC_CODE = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
local AA_NAMES = {
    A = "Alanine", R = "Arginine", N = "Asparagine", D = "Aspartate", C = "Cysteine",
    Q = "Glutamine", E = "Glutamate", G = "Glycine", H = "Histidine", I = "Isoleucine",
    L = "Leucine", K = "Lysine", M = "Methionine", F = "Phenylalanine", P = "Proline",
    S = "Serine", T = "Threonine", W = "Tryptophan", Y = "Tyrosine", V = "Valine",
}
local ROLE_CATALOG = {
    { "Glucose permease", "transport_glucose", "Imports dissolved carbon fuel" },
    { "ATP synthase", "respiration", "Converts proton motive force into ATP" },
    { "Cytochrome oxidase", "oxygen_use", "Terminal electron acceptor pathway" },
    { "Nitrate reductase", "nitrogen", "Reduces nitrate for biosynthesis" },
    { "Ammonium permease", "nitrogen", "Imports reduced nitrogen" },
    { "Phosphate transporter", "phosphate", "Imports phosphate for nucleotides" },
    { "Sulfate transporter", "sulfur", "Imports sulfur for cofactors" },
    { "Ferric siderophore receptor", "iron", "Acquires scarce iron" },
    { "DNA polymerase", "replication", "Copies the hereditary molecule" },
    { "DNA ligase", "repair", "Seals breaks in DNA" },
    { "Excision repair nuclease", "repair", "Repairs damaged nucleotides" },
    { "Ribosomal protein S", "translation", "Supports protein translation" },
    { "Ribosomal protein L", "translation", "Supports peptide assembly" },
    { "Membrane synthase", "membrane", "Builds the cell boundary" },
    { "Catalase-peroxidase", "antioxidant", "Detoxifies reactive oxygen" },
    { "Flagellin", "motility", "Builds a propulsive filament" },
    { "Chemotaxis receptor", "motility", "Senses chemical gradients" },
    { "Chaperonin GroEL-like", "folding", "Assists protein folding" },
    { "Carbonic anhydrase", "carbon", "Interconverts CO2 and bicarbonate" },
    { "Glycolytic enzyme", "glycolysis", "Harvests energy from carbon" },
    { "RNA polymerase subunit", "transcription", "Transcribes DNA into RNA" },
    { "Cell division scaffold", "division", "Coordinates septum formation" },
    { "Potassium channel", "potassium", "Maintains membrane potential and osmotic balance" },
    { "Magnesium transporter", "magnesium", "Imports magnesium for ribosomes and enzymes" },
    { "Calcium-binding regulator", "calcium", "Uses calcium as a signaling cofactor" },
    { "Zinc ABC transporter", "zinc", "Imports trace-metal cofactors" },
    { "Bicarbonate transporter", "bicarbonate", "Acquires inorganic carbon" },
    { "Sulfide:quinone oxidoreductase", "sulfide_oxidation", "Harvests electrons from reduced sulfur" },
    { "Hydrogenase complex", "hydrogen_oxidation", "Uses hydrogen as an electron donor" },
    { "Methane oxidation enzyme", "methane_oxidation", "Uses methane as a carbon and energy source" },
    { "Autoinducer synthase", "quorum", "Produces a diffusible population-density signal" },
    { "Bacteriocin-like peptide", "interference", "Produces a local competitive interference signal" },
    { "Bacteriocin immunity protein", "resistance", "Reduces sensitivity to interference compounds" },
    { "Siderophore synthesis enzyme", "siderophore", "Releases iron-chelating molecules" },
    { "DNA uptake machinery", "competence", "Imports extracellular DNA fragments" },
    { "Conjugation transfer protein", "conjugation", "Supports contact-dependent gene exchange" },
    { "Osmoprotectant transporter", "osmoregulation", "Helps manage osmotic stress" },
    { "Nitrate respiratory reductase", "nitrate_respiration", "Uses nitrate as an alternate terminal electron acceptor" },
    { "Sulfate respiratory reductase", "sulfate_respiration", "Supports low-oxygen sulfur respiration" },
}

local W, H = gfx.size()
local state = "menu"
local world = nil
local selected = nil
local selected_tab = "CELL"
local inspect_scroll = 0
local overlay_field = 0
local field_page = 0
local tool = "SELECT"
local speed_index = 2
local speeds = { 0.25, 1, 2, 4, 8 }
local paused = false
local camera_x, camera_y, camera_zoom = WORLD_W * 0.5, WORLD_H * 0.5, 0.31
local dragging = nil
local active_touches = {}
local pinch_distance = nil
local pinch_zoom = nil
local toast = ""
local toast_left = 0
local ui_hits = {}
local menu_mode = "founder"
local last_mutation_text = "No mutations recorded"
local simulation_seed = 1

local function clamp(v, lo, hi)
    return math.max(lo, math.min(hi, v))
end

local function randf(a, b)
    return a + math.random() * (b - a)
end

local function distance2(x1, y1, x2, y2)
    local dx, dy = x1 - x2, y1 - y2
    return dx * dx + dy * dy
end

local function notify(msg)
    toast = msg
    toast_left = 2.4
end

local function cell_radius(cell)
    return clamp(6.2 + math.sqrt(math.max(0.1, cell.biomass)) * 3.1, 7, 17)
end

local function codon_index(codon)
    local a = BASE_INDEX[string.sub(codon, 1, 1)]
    local b = BASE_INDEX[string.sub(codon, 2, 2)]
    local c = BASE_INDEX[string.sub(codon, 3, 3)]
    if a == nil or b == nil or c == nil then return 1 end
    return a * 16 + b * 4 + c + 1
end

local function codon_at(index)
    local n = index - 1
    local a = math.floor(n / 16) + 1
    local b = math.floor(n / 4) % 4 + 1
    local c = n % 4 + 1
    return string.sub(BASES, a, a) .. string.sub(BASES, b, b) .. string.sub(BASES, c, c)
end

local function random_codon()
    -- Avoid in-frame stop codons in the generated coding sequence.
    for _ = 1, 12 do
        local n = math.random(1, 64)
        if string.sub(GENETIC_CODE, n, n) ~= "*" then
            return codon_at(n)
        end
    end
    return "GCT"
end

local function random_dna(length)
    local chars = {}
    for i = 1, length do
        local base_index = math.random(1, 4)
        chars[i] = string.sub("ACGT", base_index, base_index)
    end
    return table.concat(chars)
end

local function promoter_score(sequence)
    -- Approximate bacterial -35/-10 promoter consensus matching. This is a
    -- game-level binding proxy, not a sigma-factor model.
    local box35, box10 = "TTGACA", "TATAAT"
    local matches = 0
    for i = 1, 6 do
        if string.sub(sequence, i, i) == string.sub(box35, i, i) then matches += 1 end
        if string.sub(sequence, i + 12, i + 12) == string.sub(box10, i, i) then matches += 1 end
    end
    return clamp(0.22 + matches / 12 * 1.20, 0.22, 1.42)
end

local function operator_parameters(sequence)
    local gc = 0
    for i = 1, #sequence do
        local base = string.sub(sequence, i, i)
        if base == "G" or base == "C" then gc += 1 end
    end
    local fraction = gc / math.max(1, #sequence)
    return clamp(0.55 + fraction * 0.78, 0.55, 1.33),
        clamp(0.12 + fraction * 0.58, 0.12, 0.70),
        string.sub(sequence, 1, 1) == "G" or string.sub(sequence, 1, 1) == "C"
end

local function mutate_sequence(sequence, chance)
    local chars, mutations = {}, 0
    for i = 1, #sequence do
        local base = string.sub(sequence, i, i)
        if math.random() < chance then
            local replacement_index = math.random(1, 4)
            local replacement = string.sub("ACGT", replacement_index, replacement_index)
            while replacement == base do
                replacement_index = math.random(1, 4)
                replacement = string.sub("ACGT", replacement_index, replacement_index)
            end
            base = replacement
            mutations += 1
        end
        chars[i] = base
    end
    return table.concat(chars), mutations
end

local function translate(dna)
    -- Translation requires an initiation codon; a start-site mutation can
    -- therefore silence the coding sequence in this simplified model.
    if string.sub(dna, 1, 3) ~= "ATG" then return "" end
    local amino = {}
    for i = 1, #dna - 2, 3 do
        local codon = string.sub(dna, i, i + 2)
        local aa = string.sub(GENETIC_CODE, codon_index(codon), codon_index(codon))
        if aa == "*" then break end
        amino[#amino + 1] = aa
    end
    return table.concat(amino)
end

local function protein_profile(sequence, role)
    local n = math.max(1, #sequence)
    local hydrophobic, charged, positive, negative, gly_pro = 0, 0, 0, 0, 0
    local aromatic, aliphatic, estimated_mass = 0, 0, 0
    local instability = 0
    local catalytic_residues = 0
    local kd = { A = 1.8, R = -4.5, N = -3.5, D = -3.5, C = 2.5, Q = -3.5, E = -3.5, G = -0.4, H = -3.2, I = 4.5, L = 3.8, K = -3.9, M = 1.9, F = 2.8, P = -1.6, S = -0.8, T = -0.7, W = -0.9, Y = -1.3, V = 4.2 }
    local mass = { A = 89, R = 174, N = 132, D = 133, C = 121, Q = 146, E = 147, G = 75, H = 155, I = 131, L = 131, K = 146, M = 149, F = 165, P = 115, S = 105, T = 119, W = 204, Y = 181, V = 117 }
    for i = 1, #sequence do
        local aa = string.sub(sequence, i, i)
        if string.find("AVILMFWY", aa, 1, true) then hydrophobic += 1 end
        if string.find("KRHDE", aa, 1, true) then charged += 1 end
        if string.find("KRH", aa, 1, true) then positive += 1 end
        if string.find("DE", aa, 1, true) then negative += 1 end
        if string.find("GP", aa, 1, true) then gly_pro += 1 end
        if string.find("FWY", aa, 1, true) then aromatic += 1 end
        if string.find("AVIL", aa, 1, true) then aliphatic += 1 end
        if string.find("HSDECK", aa, 1, true) then catalytic_residues += 1 end
        estimated_mass += mass[aa] or 110
        if i > 1 then
            if string.find("P", aa, 1, true) or string.find("G", aa, 1, true) then instability += 1.4
            elseif string.find("DEKR", aa, 1, true) then instability += 0.6 end
        end
    end
    local h = hydrophobic / n
    local mean_hydropathy = 0
    for i = 1, #sequence do mean_hydropathy += kd[string.sub(sequence, i, i)] or 0 end
    mean_hydropathy /= n
    local c = charged / n
    local stability = clamp(0.42 + (1 - math.abs(h - 0.42)) * 0.28 + c * 0.14 - gly_pro / n * 0.10, 0.18, 0.96)
    -- A weak sequence-derived enzyme proxy: catalytic residue abundance, charge,
    -- and sequence length matter, but this is not a structure/function predictor.
    local catalytic = clamp(0.10 + (catalytic_residues / n) * 1.35 + c * 0.22 + math.min(0.10, n / 900), 0.08, 0.92)
    local fold = if h > 0.52 then "MEMBRANE / HYDROPHOBIC" elseif gly_pro / n > 0.19 then "FLEXIBLE / DISORDERED" elseif c > 0.25 then "CHARGED GLOBULAR" else "COMPACT GLOBULAR"
    local pi = clamp(7 + (positive - negative) * 0.19, 3.2, 10.8)
    local structure = if #sequence > 86 and h > 0.38 then "alpha/beta domain" elseif h < 0.3 then "soluble coil" else "mixed alpha helix"
    return {
        sequence = sequence,
        length = #sequence,
        hydrophobic = h,
        charge = (positive - negative) / n,
        stability = stability,
        catalytic = catalytic,
        fold = fold,
        structure = structure,
        pi = pi,
        role = role,
        estimated_mass_kda = math.max(0.01, (estimated_mass - 18 * math.max(0, n - 1)) / 1000),
        aromaticity = aromatic / n,
        aliphatic_index = aliphatic / n * 100,
        mean_hydropathy = mean_hydropathy,
        instability_proxy = instability / n,
        catalytic_residue_fraction = catalytic_residues / n,

    }
end

local function make_gene(spec, dna)
    local sequence = dna or ("ATG" .. (function()
        local parts = {}
        local count = math.random(31, 54)
        for _ = 1, count do parts[#parts + 1] = random_codon() end
        return table.concat(parts)
    end)() .. "TAA")
    local amino = translate(sequence)
    local protein = protein_profile(amino, spec[2])
    local promoter_template = "TTGACA" .. random_dna(6) .. "TATAAT"
    local promoter_chars = {}
    for i = 1, #promoter_template do
        local base = string.sub(promoter_template, i, i)
        if math.random() < 0.13 then
            local replacement_index = math.random(1, 4)
            local replacement = string.sub("ACGT", replacement_index, replacement_index)
            while replacement == base do
                replacement_index = math.random(1, 4)
                replacement = string.sub("ACGT", replacement_index, replacement_index)
            end
            base = replacement
        end
        promoter_chars[i] = base
    end
    local promoter_dna = table.concat(promoter_chars)
    local operator_dna = random_dna(10)
    local operator_strength, sensor_threshold, sensor_represses = operator_parameters(operator_dna)
    local sensor_by_role = {
        transport_glucose = 1, glycolysis = 1, respiration = 2, oxygen_use = 2,
        nitrogen = 3, nitrate_respiration = 3, phosphate = 4, sulfur = 5,
        sulfate_respiration = 5, iron = 6, antioxidant = 23, repair = 23,
        folding = 23, division = 24, quorum = 24, interference = 24,
        competence = 27, hydrogen_oxidation = 28, methane_oxidation = 29,
        siderophore = 6,
    }
    return {
        name = spec[1], role = spec[2], description = spec[3],
        promoter_dna = promoter_dna,
        operator_dna = operator_dna,
        dna = sequence,
        promoter = promoter_score(promoter_dna),
        expression = randf(0.30, 0.90),
        sensor = sensor_by_role[spec[2]] or math.random(1, #FIELDS),
        sensor_threshold = sensor_threshold,
        sensor_hill = randf(1.2, 2.6),
        sensor_represses = sensor_represses,
        operator_strength = operator_strength,
        mrna = randf(0.08, 0.25),
        protein_amount = randf(0.32, 0.72),
        protein = protein,
    }
end

local function clone_genes(genes)
    local out = {}
    for i, gene in genes do
        -- Copy inherited state directly; cloning should not consume random
        -- numbers or silently redesign a promoter/operator region.
        out[i] = {
            name = gene.name,
            role = gene.role,
            description = gene.description,
            promoter_dna = gene.promoter_dna,
            operator_dna = gene.operator_dna,
            dna = gene.dna,
            promoter = gene.promoter,
            expression = gene.expression,
            sensor = gene.sensor,
            sensor_threshold = gene.sensor_threshold,
            sensor_hill = gene.sensor_hill,
            sensor_represses = gene.sensor_represses,
            operator_strength = gene.operator_strength,
            mrna = gene.mrna,
            protein_amount = gene.protein_amount,
            protein = gene.protein,
            is_plasmid = gene.is_plasmid,
        }
    end
    return out
end

local function build_proteome(cell)
    local trait_names = {
        "transport", "glucose", "respiration", "oxygen", "nitrogen", "phosphate", "sulfur", "iron",
        "replication", "repair", "translation", "membrane", "antioxidant", "motility", "folding",
        "carbon", "division", "glycolysis", "transcription", "potassium", "magnesium", "calcium",
        "zinc", "bicarbonate", "sulfide_oxidation", "hydrogen_oxidation", "methane_oxidation",
        "quorum", "interference", "resistance", "siderophore", "competence", "conjugation",
        "osmoregulation", "nitrate_respiration", "sulfate_respiration",
    }
    local traits = {}
    for _, name in trait_names do traits[name] = 0 end
    local proteins = {}
    for _, gene in cell.genes do
        local p = gene.protein
        local abundance = clamp(gene.protein_amount or 0.4, 0, 3.0)
        local potency = if p.length > 0 then p.stability * (0.28 + p.catalytic) * gene.promoter * gene.expression * (0.35 + abundance) * 2.45 else 0
        local role = gene.role
        if role == "transport_glucose" then traits.glucose += potency; traits.transport += potency
        elseif role == "respiration" then traits.respiration += potency
        elseif role == "oxygen_use" then traits.oxygen += potency
        elseif role == "nitrogen" then traits.nitrogen += potency; traits.transport += potency
        elseif role == "phosphate" then traits.phosphate += potency; traits.transport += potency
        elseif role == "sulfur" then traits.sulfur += potency; traits.transport += potency
        elseif role == "iron" then traits.iron += potency; traits.transport += potency
        elseif role == "replication" then traits.replication += potency
        elseif role == "repair" then traits.repair += potency
        elseif role == "translation" then traits.translation += potency
        elseif role == "membrane" then traits.membrane += potency
        elseif role == "antioxidant" then traits.antioxidant += potency
        elseif role == "motility" then traits.motility += potency
        elseif role == "folding" then traits.folding += potency
        elseif role == "carbon" then traits.carbon += potency
        elseif role == "division" then traits.division += potency
        elseif role == "glycolysis" then traits.glycolysis += potency
        elseif role == "transcription" then traits.transcription += potency
        elseif role == "potassium" then traits.potassium += potency
        elseif role == "magnesium" then traits.magnesium += potency
        elseif role == "calcium" then traits.calcium += potency
        elseif role == "zinc" then traits.zinc += potency
        elseif role == "bicarbonate" then traits.bicarbonate += potency
        elseif role == "sulfide_oxidation" then traits.sulfide_oxidation += potency
        elseif role == "hydrogen_oxidation" then traits.hydrogen_oxidation += potency
        elseif role == "methane_oxidation" then traits.methane_oxidation += potency
        elseif role == "quorum" then traits.quorum += potency
        elseif role == "interference" then traits.interference += potency
        elseif role == "resistance" then traits.resistance += potency
        elseif role == "siderophore" then traits.siderophore += potency
        elseif role == "competence" then traits.competence += potency
        elseif role == "conjugation" then traits.conjugation += potency
        elseif role == "osmoregulation" then traits.osmoregulation += potency
        elseif role == "nitrate_respiration" then traits.nitrate_respiration += potency
        elseif role == "sulfate_respiration" then traits.sulfate_respiration += potency end
        proteins[#proteins + 1] = gene
    end
    for key, value in traits do traits[key] = math.min(4.0, value) end
    cell.traits = traits
    cell.proteins = proteins
end

local function make_genome()
    local by_role = {}
    for _, spec in ROLE_CATALOG do by_role[spec[2]] = spec end
    local genes = {}
    -- A minimal housekeeping backbone keeps the cell capable of maintaining and
    -- copying its genome. Accessory functions are variable between founders.
    local essential = {
        "replication", "repair", "transcription", "translation", "membrane",
        "glycolysis", "division", "folding", "transport_glucose", "nitrogen",
        "phosphate", "sulfur", "iron", "potassium", "magnesium",
    }
    local used = {}
    for _, role in essential do
        local spec = by_role[role]
        if spec then genes[#genes + 1] = make_gene(spec); used[role] = true end
    end
    local candidates = {}
    for _, spec in ROLE_CATALOG do
        if not used[spec[2]] then candidates[#candidates + 1] = spec end
    end
    local accessory_count = math.random(5, 10)
    for _ = 1, accessory_count do
        if #candidates == 0 then break end
        local index = math.random(1, #candidates)
        local spec = table.remove(candidates, index)
        genes[#genes + 1] = make_gene(spec)
    end
    return genes
end

local function mutate_genome(genes, fidelity)
    local result = clone_genes(genes)
    local mutations = 0
    -- Accelerated for visible evolution, but still lower than a typical
    -- teaching-sandbox mutation rate per simulated genome replication.
    local mutation_chance = 0.000008 * (1 - clamp(fidelity, 0, 1) * 0.82)
    for _, gene in result do
        local coding, coding_mutations = mutate_sequence(gene.dna, mutation_chance)
        local promoter_dna, promoter_mutations = mutate_sequence(gene.promoter_dna, mutation_chance * 4)
        local operator_dna, operator_mutations = mutate_sequence(gene.operator_dna, mutation_chance * 4)
        mutations += coding_mutations + promoter_mutations + operator_mutations
        if coding_mutations > 0 then
            local rebuilt = make_gene({ gene.name, gene.role, gene.description }, coding)
            gene.dna = rebuilt.dna
            gene.protein = rebuilt.protein
        end
        if promoter_mutations > 0 then
            gene.promoter_dna = promoter_dna
            gene.promoter = promoter_score(promoter_dna)
        end
        if operator_mutations > 0 then
            gene.operator_dna = operator_dna
            gene.operator_strength, gene.sensor_threshold, gene.sensor_represses = operator_parameters(operator_dna)
        end
        if math.random() < 0.00035 then
            gene.sensor = math.random(1, #FIELDS)
            gene.sensor_threshold = randf(0.08, 0.78)
            mutations += 1
        end
    end
    if #result < 40 and #result > 0 and math.random() < 0.012 then
        -- Segmental duplication copies coding and regulatory loci together.
        local source = result[math.random(1, #result)]
        local duplicate = clone_genes({ source })[1]
        duplicate.name = duplicate.name .. " copy"
        duplicate.promoter = clamp(duplicate.promoter * randf(0.78, 1.22), 0.12, 1.8)
        duplicate.mrna = duplicate.mrna * 0.5
        duplicate.protein_amount = duplicate.protein_amount * 0.5
        result[#result + 1] = duplicate
        mutations += 1
    elseif #result > 9 and math.random() < 0.008 then
        table.remove(result, math.random(1, #result))
        mutations += 1
    end
    return result, mutations
end

local function genome_dna(genes)
    local out = {}
    for _, gene in genes do
        out[#out + 1] = gene.promoter_dna or ""
        out[#out + 1] = gene.operator_dna or ""
        out[#out + 1] = gene.dna
    end
    return table.concat(out, "")
end

local function make_cell(x, y, generation, genes, mutation_count, biomass)
    local cell = {
        id = world.next_id,
        x = x, y = y,
        vx = randf(-9, 9), vy = randf(-9, 9),
        biomass = biomass or 1.0,
        energy = randf(63, 82), health = 1,
        age = 0,
        generation = generation or 0,
        mutation_count = mutation_count or 0,
        division_count = 0,
        dna_integrity = 1,
        genes = genes or make_genome(),
        stores = { C = 2.4, N = 1.0, P = 0.6, S = 0.4, Fe = 0.2, water = 2.0, K = 0.6, Mg = 0.35, Ca = 0.25, Zn = 0.08, amino = 0.35, lipid = 0.25 },
        pH = randf(6.7, 7.5), membrane_potential = randf(0.65, 0.95),
        ros = 0.04, protein_damage = 0.02, ribosome_capacity = randf(0.75, 1.1),
        protein_pool = 0, division_readiness = 0,
        replication_progress = 0, septum_progress = 0,
        adp = 18, nadh = 0.45, nadplus = 1.55, proton_gradient = randf(0.55, 0.85),
        temperature = 24, osmotic_stress = 0,
        plasmid_count = 0,
        color = gfx.hsv(randf(0.35, 0.58), randf(0.50, 0.75), randf(0.78, 0.98)),
        expression_phase = randf(0, PI * 2),
        last_growth = 0,
        alive = true,
    }
    world.next_id += 1
    cell.dna = genome_dna(cell.genes)
    build_proteome(cell)
    return cell
end

local function add_cell(x, y, generation, genes, mutation_count, biomass)
    if #world.cells >= MAX_CELLS then
        notify("Population limit reached: " .. MAX_CELLS)
        return nil
    end
    local cell = make_cell(x, y, generation, genes, mutation_count, biomass)
    world.cells[#world.cells + 1] = cell
    world.total_born += 1
    return cell
end

local function field_index(x, y)
    local gx = clamp(math.floor(x / TILE), 0, COLS - 1)
    local gy = clamp(math.floor(y / TILE), 0, ROWS - 1)
    return gy * COLS + gx + 1
end

local function field_sample(x, y, field)
    return world.fields[field][field_index(x, y)]
end

local function field_take(x, y, field, amount)
    local idx = field_index(x, y)
    local value = world.fields[field][idx]
    local taken = math.min(value, amount)
    world.fields[field][idx] = value - taken
    return taken
end

local function generate_environment(kind)
    local env = {
        fields = {}, next_fields = {}, sources = {},
        spots = {}, cells = {}, next_id = 1,
        time = 0, metabolism_accum = 0, diffusion_accum = 0,
        environmental_ph = 7.1, total_protein_synthesized = 0, total_atp_generated = 0,
        total_born = 0, total_divisions = 0, total_deaths = 0,
        mutations_total = 0, population_peak = 0,
        abiotic_events = 0,
        dna_pool = {}, ecology_accum = 0,
        base_temperature = if kind == "vent" then 43 else if kind == "rich" then 27 else 22,
        salinity = if kind == "vent" then 0.72 else 0.48,
    }
    local multipliers = if kind == "rich" then { 1.9, 1.2, 1.7, 1.5, 1.4, 1.5, 1.6, 1.0, 1.0, 1.6, 1.4, 1.3, 1.5, 1.1, 0.7, 1.4, 1.5, 1.3, 1.8, 1.5, 1.2, 1.4, 1.0, 1.4, 0.6, 1.1, 1.0, 0.8, 0.9 }
        elseif kind == "vent" then { 0.75, 0.28, 1.2, 1.3, 1.7, 1.5, 1.7, 1.4, 1.0, 1.1, 1.2, 0.9, 1.1, 1.3, 2.7, 1.2, 1.8, 1.3, 1.1, 1.0, 1.2, 1.5, 1.0, 0.7, 0.4, 1.6, 1.0, 1.8, 1.5 }
        else { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 }
    local spots = {}
    for s = 1, 26 do
        local x, y = randf(160, WORLD_W - 160), randf(160, WORLD_H - 160)
        local strengths = {}
        for f = 1, #FIELDS do strengths[f] = 0 end
        local main = math.random(1, 8)
        strengths[main] = randf(16, 42) * multipliers[main]
        strengths[1] += randf(3, 14) * multipliers[1]
        strengths[2] += randf(2, 12) * multipliers[2]
        strengths[3] += randf(2, 13) * multipliers[3]
        strengths[4] += randf(2, 11) * multipliers[4]
        strengths[5] += randf(2, 10) * multipliers[5]
        strengths[6] += randf(1, 8) * multipliers[6]
        strengths[7] += randf(1, 10) * multipliers[7]
        strengths[8] += randf(1, 9)
        strengths[10] += randf(1, 12) * multipliers[10]
        strengths[11] += randf(1, 10) * multipliers[11]
        strengths[12] += randf(1, 9) * multipliers[12]
        strengths[13] += randf(1, 7) * multipliers[13]
        strengths[14] += randf(1, 11) * multipliers[14]
        strengths[15] += randf(2, 18) * multipliers[15]
        strengths[24] += randf(0.1, 0.8) * multipliers[24]
        strengths[26] += randf(0.1, 1.2) * multipliers[26]
        strengths[27] += randf(0.1, 0.7) * multipliers[27]
        strengths[28] += randf(2, 18) * multipliers[28]
        strengths[29] += randf(1, 12) * multipliers[29]
        spots[#spots + 1] = { x = x, y = y, radius = randf(170, 460), strengths = strengths }
    end
    env.spots = spots
    for f, definition in FIELDS do
        local values = table.create(FIELD_COUNT, definition.base * multipliers[f])
        local next_values = table.create(FIELD_COUNT, 0)
        local source_values = table.create(FIELD_COUNT, 0)
        for gy = 0, ROWS - 1 do
            for gx = 0, COLS - 1 do
                local idx = gy * COLS + gx + 1
                local wx, wy = (gx + 0.5) * TILE, (gy + 0.5) * TILE
                local value = definition.base * multipliers[f]
                local source = 0
                for _, spot in spots do
                    local d2 = distance2(wx, wy, spot.x, spot.y)
                    local r = spot.radius
                    if d2 < r * r * 5 then
                        local gaussian = math.exp(-d2 / (r * r * 1.6))
                        value += spot.strengths[f] * gaussian
                        source += spot.strengths[f] * gaussian * 0.0007
                    end
                end
                if f == 2 then value += 10 * math.sin(wx / 760) * math.cos(wy / 880) end
                if f == 8 then value += 4 * math.sin(wy / 510) end
                values[idx] = clamp(value, 0, 100)
                source_values[idx] = source
            end
        end
        env.fields[f] = values
        env.next_fields[f] = next_values
        env.sources[f] = source_values
    end
    return env
end

local function initialize_world(kind, starter_count)
    simulation_seed = math.floor(time.now() * 100000) + math.random(1, 999999)
    math.randomseed(simulation_seed)
    world = generate_environment(kind)
    last_mutation_text = "Founder initialized"
    selected = nil
    selected_tab = "CELL"
    inspect_scroll = 0
    overlay_field = 0
    field_page = 0
    tool = "SELECT"
    paused = false
    speed_index = 2
    camera_x, camera_y, camera_zoom = WORLD_W * 0.5, WORLD_H * 0.5, 0.31
    if starter_count > 0 then
        for i = 1, starter_count do
            local x = WORLD_W * 0.5 + randf(-520, 520)
            local y = WORLD_H * 0.5 + randf(-420, 420)
            local cell = add_cell(x, y, 0, nil, 0, randf(0.9, 1.25))
            if cell and i == 1 then selected = cell end
        end
    end
    state = "sim"
    notify(if starter_count == 0 then "Primordial environment initialized. Seed a cell to begin." else "Founder genome translated. Asexual lineage is live.")
end

local function local_chemistry(cell)
    local values = {}
    for f = 1, #FIELDS do values[f] = field_sample(cell.x, cell.y, f) end
    return values
end

local function michaelis_menten(substrate, km)
    if substrate <= 0 then return 0 end
    return substrate / (km + substrate)
end

local function gene_expression(cell, chem, dt)
    local energy_signal = clamp(cell.energy / 90, 0, 1)
    local oxygen = chem[2] / 100
    local glucose = chem[1] / 100
    local nitrogen = (chem[3] + chem[7] + chem[21] + chem[22]) / 400
    local oxidative_signal = chem[23] / 100 + cell.ros
    local phosphate_signal = chem[4] / 100
    local carbon_signal = (chem[1] + chem[14] + chem[18]) / 300
    local transcription_capacity = clamp((cell.traits.transcription or 0) + 0.12, 0.08, 2.8)
    local translation_capacity = clamp((cell.traits.translation or 0) + 0.08, 0.05, 2.8)
    for _, gene in cell.genes do
        local role = gene.role
        local factor = 0.72
        if role == "respiration" or role == "oxygen_use" then factor = 0.18 + oxygen * 1.5
        elseif role == "glycolysis" or role == "transport_glucose" then factor = 0.25 + glucose * 1.35
        elseif role == "nitrogen" or role == "nitrate_respiration" then factor = 0.25 + nitrogen * 1.5
        elseif role == "antioxidant" or role == "resistance" then factor = 0.30 + oxidative_signal * 0.8
        elseif role == "repair" or role == "replication" then factor = 0.30 + (1 - cell.dna_integrity) * 1.1
        elseif role == "division" then factor = 0.22 + math.min(1.0, cell.biomass * 0.36)
        elseif role == "motility" then factor = 0.25 + (cell.energy < 38 and 0.55 or 0.12)
        elseif role == "translation" then factor = 0.20 + energy_signal * cell.ribosome_capacity
        elseif role == "phosphate" then factor = 0.20 + phosphate_signal * 1.5
        elseif role == "carbon" then factor = 0.22 + carbon_signal * 1.4
        elseif role == "sulfide_oxidation" or role == "sulfate_respiration" then factor = 0.20 + chem[15] / 70
        elseif role == "folding" then factor = 0.32 + cell.protein_damage * 1.8 + oxidative_signal * 0.2
        elseif role == "membrane" then factor = 0.35 + math.abs(cell.membrane_potential - 0.78)
        elseif role == "quorum" or role == "interference" then factor = 0.25 + chem[24] / 55
        elseif role == "competence" then factor = 0.18 + chem[27] / 50
        elseif role == "siderophore" then factor = 0.20 + (1 - chem[6] / 100) * 1.4
        elseif role == "hydrogen_oxidation" then factor = 0.20 + chem[28] / 65
        elseif role == "methane_oxidation" then factor = 0.20 + chem[29] / 65
        elseif role == "osmoregulation" then factor = 0.3 + world.salinity * 0.7
        elseif role == "conjugation" then factor = 0.2 + chem[24] / 70
        end

        -- Every locus carries its own inherited sensor/operator parameters. The
        -- Hill-like gate is a compact transcription-factor model, not a full GRN.
        local sensor_value = (chem[gene.sensor] or 0) / 100
        local threshold = math.max(0.015, gene.sensor_threshold or 0.3)
        local hill = clamp(gene.sensor_hill or 1.8, 1, 4)
        local sig = sensor_value ^ hill
        local gate = sig / (threshold ^ hill + sig + 0.00001)
        if gene.sensor_represses then gate = 1 - gate end
        local regulatory = 0.48 + gate * (gene.operator_strength or 1)
        local target = clamp(gene.promoter * factor * regulatory, 0.015, 1.9)
        gene.expression += (target - gene.expression) * clamp(dt * 0.9, 0, 0.35)

        local transcription = gene.expression * transcription_capacity
        gene.mrna = clamp((gene.mrna or 0) + dt * (0.12 * transcription - 0.34 * (gene.mrna or 0)), 0, 2.5)
        local translation = (gene.mrna or 0) * translation_capacity * cell.ribosome_capacity * energy_signal
        gene.protein_amount = clamp((gene.protein_amount or 0) + dt * (0.075 * translation - 0.022 * (gene.protein_amount or 0)), 0.02, 3.0)
    end
    build_proteome(cell)
end

local function divide_cell(cell)
    if #world.cells >= MAX_CELLS then return end
    local fidelity = clamp((cell.traits.repair or 0) / 2.6 * cell.dna_integrity, 0, 1)
    local child_genes, mutation_n = mutate_genome(cell.genes, fidelity)
    local inherited = cell.mutation_count + mutation_n
    local child_biomass = cell.biomass * 0.50
    cell.biomass *= 0.50
    local child = add_cell(
        clamp(cell.x + randf(-cell_radius(cell) * 2.4, cell_radius(cell) * 2.4), 8, WORLD_W - 8),
        clamp(cell.y + randf(-cell_radius(cell) * 2.4, cell_radius(cell) * 2.4), 8, WORLD_H - 8),
        cell.generation + 1, child_genes, inherited, child_biomass
    )
    if child then
        child.energy = cell.energy * 0.47
        cell.energy *= 0.53
        child.adp = cell.adp * 0.48; cell.adp *= 0.52
        child.nadh = cell.nadh; child.nadplus = cell.nadplus
        child.proton_gradient = cell.proton_gradient
        for key, value in cell.stores do
            child.stores[key] = value * 0.48
            cell.stores[key] = value * 0.52
        end
        child.health = cell.health
        child.pH = cell.pH
        child.membrane_potential = cell.membrane_potential
        child.ros = cell.ros * 0.5
        child.protein_damage = cell.protein_damage * 0.5
        child.ribosome_capacity = cell.ribosome_capacity
        child.protein_pool = cell.protein_pool * 0.5
        cell.protein_pool *= 0.5
        child.dna_integrity = cell.dna_integrity * 0.995
        cell.dna_integrity *= 0.995
        cell.replication_progress = 0
        cell.septum_progress = 0
        child.replication_progress = 0
        child.septum_progress = 0
        cell.division_count += 1
        world.total_divisions += 1
        world.mutations_total += mutation_n
        if mutation_n > 0 then
            last_mutation_text = string.format("Cell %d: %d mutation event(s)", child.id, mutation_n)
        else
            last_mutation_text = string.format("Cell %d: high-fidelity copy", child.id)
        end
    end
end

local function release_extracellular_dna(cell)
    local idx = field_index(cell.x, cell.y)
    world.fields[27][idx] = clamp(world.fields[27][idx] + 1.8 + #cell.genes * 0.035, 0, 100)
    for _, gene in cell.genes do
        if #world.dna_pool >= 420 then break end
        world.dna_pool[#world.dna_pool + 1] = {
            x = cell.x + randf(-24, 24), y = cell.y + randf(-24, 24),
            gene = clone_genes({ gene })[1], age = 0,
        }
    end
end

local function has_role(cell, role)
    for _, gene in cell.genes do
        if gene.role == role then return true end
    end
    return false
end

local function acquire_gene(cell, source_gene)
    if #cell.genes >= 40 or has_role(cell, source_gene.role) then return false end
    local acquired = clone_genes({ source_gene })[1]
    acquired.is_plasmid = true
    acquired.promoter = clamp(acquired.promoter * randf(0.78, 1.18), 0.12, 1.8)
    cell.genes[#cell.genes + 1] = acquired
    cell.dna = genome_dna(cell.genes)
    cell.plasmid_count += 1
    build_proteome(cell)
    return true
end

local function ecology_step(dt)
    -- Environmental DNA fragments can be acquired by naturally competent cells.
    for _, cell in world.cells do
        if (cell.traits.competence or 0) > 0.16 and #world.dna_pool > 0 and math.random() < dt * 0.012 * cell.traits.competence then
            local best, best_d2 = nil, 190 * 190
            for i, fragment in world.dna_pool do
                local d2 = distance2(cell.x, cell.y, fragment.x, fragment.y)
                if d2 < best_d2 then best, best_d2 = i, d2 end
            end
            if best then
                local fragment = table.remove(world.dna_pool, best)
                if acquire_gene(cell, fragment.gene) then
                    local idx = field_index(cell.x, cell.y)
                    world.fields[27][idx] = math.max(0, world.fields[27][idx] - 0.5)
                    world.mutations_total += 1
                    last_mutation_text = string.format("Cell %d acquired %s by transformation", cell.id, fragment.gene.name)
                end
            end
        end
    end

    -- Contact-limited gene transfer is binned spatially to avoid an O(n^2)
    -- all-pairs search in large populations.
    local bins = {}
    local bin_size = 180
    for _, cell in world.cells do
        local bx, by = math.floor(cell.x / bin_size), math.floor(cell.y / bin_size)
        local key = tostring(bx) .. ":" .. tostring(by)
        bins[key] = bins[key] or {}
        table.insert(bins[key], cell)
    end
    for _, donor in world.cells do
        if (donor.traits.conjugation or 0) > 0.20 and math.random() < dt * 0.018 * donor.traits.conjugation then
            local bx, by = math.floor(donor.x / bin_size), math.floor(donor.y / bin_size)
            local candidates = {}
            for oy = -1, 1 do
                for ox = -1, 1 do
                    local bucket = bins[tostring(bx + ox) .. ":" .. tostring(by + oy)]
                    if bucket then
                        for _, other in bucket do
                            if other ~= donor and (other.traits.competence or 0) > 0.10
                                and distance2(donor.x, donor.y, other.x, other.y) < 62 * 62 then
                                candidates[#candidates + 1] = other
                            end
                        end
                    end
                end
            end
            if #candidates > 0 then
                local recipient = candidates[math.random(1, #candidates)]
                local transferable = {}
                for _, gene in donor.genes do
                    if gene.is_plasmid or (gene.role ~= "replication" and gene.role ~= "transcription"
                        and gene.role ~= "translation" and gene.role ~= "membrane" and gene.role ~= "division") then
                        if not has_role(recipient, gene.role) then transferable[#transferable + 1] = gene end
                    end
                end
                if #transferable > 0 and acquire_gene(recipient, transferable[math.random(1, #transferable)]) then
                    donor.energy = math.max(0, donor.energy - 0.8)
                    recipient.energy = math.max(0, recipient.energy - 0.45)
                    world.mutations_total += 1
                    last_mutation_text = string.format("Horizontal transfer: cell %d -> %d", donor.id, recipient.id)
                end
            end
        end
    end

    -- Extracellular DNA decays; fragments that persist too long are removed.
    for i = #world.dna_pool, 1, -1 do
        local fragment = world.dna_pool[i]
        fragment.age += dt
        if fragment.age > 520 then table.remove(world.dna_pool, i) end
    end
end

local function metabolism_step(dt)
    if not world then return end
    for i = #world.cells, 1, -1 do
        local cell = world.cells[i]
        cell.age += dt
        local chem = local_chemistry(cell)
        gene_expression(cell, chem, dt)
        local tr = cell.traits
        local idx = field_index(cell.x, cell.y)

        -- Passive gas diffusion plus transporter-limited uptake. Missing transport
        -- loci produce only a tiny leak instead of granting every cell every nutrient.
        local glucose = field_take(cell.x, cell.y, 1,
            dt * (0.045 + tr.glucose * 1.75) * michaelis_menten(chem[1], 5))
        local oxygen_capacity = clamp(tr.oxygen * 0.55 + tr.respiration * 0.45, 0, 1.4)
        local oxygen_need = glucose * (0.65 + tr.respiration * 0.35)
        local oxygen = field_take(cell.x, cell.y, 2,
            math.min(oxygen_need, dt * (0.015 + oxygen_capacity * 0.90) * michaelis_menten(chem[2], 4)))
        local nitrate = field_take(cell.x, cell.y, 3,
            dt * (0.004 + tr.nitrogen * 0.20) * michaelis_menten(chem[3], 7))
        local nitrate_resp = field_take(cell.x, cell.y, 3,
            dt * tr.nitrate_respiration * 0.12 * michaelis_menten(chem[3], 7))
        local ammonium = field_take(cell.x, cell.y, 7,
            dt * (0.006 + tr.nitrogen * 0.22) * michaelis_menten(chem[7], 5))
        local phosphate = field_take(cell.x, cell.y, 4,
            dt * (0.004 + tr.phosphate * 0.16) * michaelis_menten(chem[4], 4))
        local sulfate = field_take(cell.x, cell.y, 5,
            dt * (0.003 + tr.sulfur * 0.10) * michaelis_menten(chem[5], 5))
        local sulfate_resp = field_take(cell.x, cell.y, 5,
            dt * tr.sulfate_respiration * 0.08 * michaelis_menten(chem[5], 5))
        local iron_multiplier = 1 + clamp(tr.siderophore * 0.55, 0, 1.2) * michaelis_menten(chem[26], 1)
        local iron = field_take(cell.x, cell.y, 6,
            dt * (0.002 + tr.iron * 0.075) * iron_multiplier * michaelis_menten(chem[6], 3))
        local water = field_take(cell.x, cell.y, 9, dt * 0.09 * michaelis_menten(chem[9], 4))
        local potassium = field_take(cell.x, cell.y, 10,
            dt * (0.006 + tr.potassium * 0.12 + tr.osmoregulation * 0.05) * michaelis_menten(chem[10], 6))
        local magnesium = field_take(cell.x, cell.y, 11,
            dt * (0.005 + tr.magnesium * 0.10) * michaelis_menten(chem[11], 5))
        local calcium = field_take(cell.x, cell.y, 12,
            dt * (0.003 + tr.calcium * 0.07) * michaelis_menten(chem[12], 4))
        local zinc = field_take(cell.x, cell.y, 13,
            dt * (0.001 + tr.zinc * 0.035) * michaelis_menten(chem[13], 2))
        local bicarbonate = field_take(cell.x, cell.y, 14,
            dt * (0.003 + tr.bicarbonate * 0.10) * michaelis_menten(chem[14], 8))
        local sulfide = field_take(cell.x, cell.y, 15,
            dt * (0.002 + tr.sulfide_oxidation * 0.12) * michaelis_menten(chem[15], 3))
        local amino_acids = field_take(cell.x, cell.y, 19,
            dt * (0.003 + tr.translation * 0.05) * michaelis_menten(chem[19], 4))
        local fatty_acids = field_take(cell.x, cell.y, 20,
            dt * (0.002 + tr.membrane * 0.045) * michaelis_menten(chem[20], 3))
        local nitrite = field_take(cell.x, cell.y, 21,
            dt * (0.002 + tr.nitrogen * 0.045) * michaelis_menten(chem[21], 4))
        local urea = field_take(cell.x, cell.y, 22,
            dt * (0.002 + tr.nitrogen * 0.03) * michaelis_menten(chem[22], 4))
        local acetate = field_take(cell.x, cell.y, 17, dt * (0.003 + tr.glycolysis * 0.035) * michaelis_menten(chem[17], 4))
        local pyruvate = field_take(cell.x, cell.y, 18, dt * (0.003 + tr.glycolysis * 0.03) * michaelis_menten(chem[18], 4))
        local hydrogen = field_take(cell.x, cell.y, 28,
            dt * (0.002 + tr.hydrogen_oxidation * 0.18) * michaelis_menten(chem[28], 3))
        local methane = field_take(cell.x, cell.y, 29,
            dt * (0.001 + tr.methane_oxidation * 0.12) * michaelis_menten(chem[29], 4))

        -- Redox pathways: glycolysis feeds fermentation or respiration. Oxygen is
        -- preferred; nitrate/sulfate become alternate acceptors only when their
        -- reductase module is present. Yields are abstract normalized ATP units.
        local glycolytic_flux = glucose * clamp(0.58 + tr.glycolysis * 0.46, 0.45, 1.0)
        local aerobic_fraction = if oxygen_need > 0 then clamp(oxygen / oxygen_need, 0, 1) else 0
        aerobic_fraction *= clamp(tr.respiration * 0.95 + tr.oxygen * 0.25, 0, 1)
        local nitrate_fraction = (1 - aerobic_fraction) * clamp(tr.nitrate_respiration * 0.75, 0, 1)
            * michaelis_menten(nitrate_resp, 0.008)
        local sulfate_fraction = (1 - aerobic_fraction - nitrate_fraction) * clamp(tr.sulfate_respiration * 0.7, 0, 1)
            * michaelis_menten(sulfate_resp, 0.008)
        local fermentation_fraction = clamp(1 - aerobic_fraction - nitrate_fraction - sulfate_fraction, 0, 1)
        local electron_donor_flux = hydrogen * tr.hydrogen_oxidation + sulfide * tr.sulfide_oxidation
            + methane * tr.methane_oxidation * 0.65
        local nadh_produced = glycolytic_flux * 0.42 + electron_donor_flux * 0.28
        local nadh_oxidized = glycolytic_flux * (aerobic_fraction + nitrate_fraction * 0.58 + sulfate_fraction * 0.32)
        cell.nadh = clamp(cell.nadh + nadh_produced - nadh_oxidized, 0, 2.0)
        cell.nadplus = clamp(2.0 - cell.nadh, 0, 2.0)
        local redox_capacity = clamp(cell.nadplus / 0.9, 0.08, 1.0)
        local atp_from_glycolysis = glycolytic_flux * (0.55 + fermentation_fraction * 0.25)
        local atp_from_respiration = glycolytic_flux * (2.0 * aerobic_fraction + 1.05 * nitrate_fraction + 0.62 * sulfate_fraction)
        local atp_from_alt_donors = electron_donor_flux * (0.55 + aerobic_fraction * 0.9)
        local proton_pumping = aerobic_fraction * 0.13 + nitrate_fraction * 0.055 + sulfate_fraction * 0.035
        cell.proton_gradient = clamp(cell.proton_gradient + dt * (proton_pumping - tr.respiration * 0.025 - 0.012), 0.02, 1.5)
        local atp_synthase_flux = math.min(cell.proton_gradient, cell.adp / 50) * tr.respiration * 0.34
        local atp_yield = (atp_from_glycolysis + atp_from_respiration + atp_from_alt_donors) * redox_capacity
            + atp_synthase_flux * dt * 2.2

        -- Assimilation and storage. Carbon and nitrogen can be assimilated into
        -- amino-acid precursors; fatty-acid synthesis consumes carbon and ATP.
        local n_assimilated = nitrate * 0.70 + ammonium * 0.90 + nitrite * 0.35 + urea * 0.22
        cell.stores.C += glucose * 0.34 + acetate * 0.55 + pyruvate * 0.46 + methane * tr.methane_oxidation * 0.12
            + bicarbonate * tr.carbon * 0.10
        cell.stores.N += n_assimilated
        cell.stores.P += phosphate * 0.82
        cell.stores.S += sulfate * 0.76
        cell.stores.Fe += iron * 0.9
        cell.stores.water += water
        cell.stores.K += potassium * 0.85
        cell.stores.Mg += magnesium * 0.85
        cell.stores.Ca += calcium * 0.80
        cell.stores.Zn += zinc * 0.90
        cell.stores.amino += amino_acids + n_assimilated * 0.14 + glucose * 0.035
        cell.stores.lipid += fatty_acids + glucose * tr.membrane * 0.025
        cell.stores.C = clamp(cell.stores.C, 0, 18)
        cell.stores.N = clamp(cell.stores.N, 0, 5)
        cell.stores.P = clamp(cell.stores.P, 0, 2.5)
        cell.stores.S = clamp(cell.stores.S, 0, 2.0)
        cell.stores.Fe = clamp(cell.stores.Fe, 0, 1.0)
        cell.stores.water = clamp(cell.stores.water, 0, 8)
        cell.stores.K = clamp(cell.stores.K, 0, 3.0)
        cell.stores.Mg = clamp(cell.stores.Mg, 0, 2.0)
        cell.stores.Ca = clamp(cell.stores.Ca, 0, 1.5)
        cell.stores.Zn = clamp(cell.stores.Zn, 0, 0.5)
        cell.stores.amino = clamp(cell.stores.amino, 0, 3.0)
        cell.stores.lipid = clamp(cell.stores.lipid, 0, 2.0)

        -- Secreted metabolites couple neighboring cells into an ecosystem.
        world.fields[8][idx] = clamp(world.fields[8][idx] + glycolytic_flux * 0.28 + methane * 0.18, 0, 100)
        world.fields[16][idx] = clamp(world.fields[16][idx] + glycolytic_flux * fermentation_fraction * 0.30, 0, 100)
        world.fields[17][idx] = clamp(world.fields[17][idx] + glycolytic_flux * 0.045, 0, 100)
        world.fields[18][idx] = clamp(world.fields[18][idx] + glycolytic_flux * 0.065, 0, 100)
        world.fields[21][idx] = clamp(world.fields[21][idx] + nitrate * 0.10, 0, 100)
        world.fields[24][idx] = clamp(world.fields[24][idx] + dt * tr.quorum * cell.biomass * 0.08, 0, 100)
        world.fields[25][idx] = clamp(world.fields[25][idx] + dt * tr.interference * chem[24] * 0.0025, 0, 100)
        world.fields[26][idx] = clamp(world.fields[26][idx] + dt * tr.siderophore * (1 - chem[6] / 100) * 0.018, 0, 100)

        local translation_cost = dt * (0.035 + tr.translation * 0.055) * cell.ribosome_capacity
        local maintenance = dt * (0.22 + cell.biomass * 0.11 + cell.protein_damage * 0.12)
        local atp_used = maintenance + translation_cost
        cell.energy = clamp(cell.energy + atp_yield - atp_used, 0, 150)
        cell.adp = clamp(cell.adp + atp_used * 0.35 - atp_yield * 0.22, 0, 150)
        world.total_atp_generated += math.max(0, atp_yield)
        cell.protein_pool = math.max(0, cell.protein_pool + dt * tr.translation * 0.012 - dt * 0.0022)
        world.total_protein_synthesized += dt * tr.translation * 0.012
        cell.ribosome_capacity = clamp(cell.ribosome_capacity + (tr.translation * 0.0008 - 0.00065) * dt, 0.20, 1.8)

        local nutrient_factor = math.min(
            clamp(cell.stores.N / 0.22, 0, 1), clamp(cell.stores.P / 0.10, 0, 1),
            clamp(cell.stores.S / 0.035, 0, 1), clamp(cell.stores.Fe / 0.012, 0, 1),
            clamp(cell.stores.C / 0.34, 0, 1), clamp(cell.stores.water / 0.35, 0, 1),
            clamp(cell.stores.K / 0.10, 0, 1), clamp(cell.stores.Mg / 0.06, 0, 1),
            clamp(cell.stores.Ca / 0.035, 0, 1), clamp(cell.stores.Zn / 0.008, 0, 1),
            clamp(cell.stores.amino / 0.075, 0, 1), clamp(cell.stores.lipid / 0.05, 0, 1)
        )
        local energy_factor = clamp((cell.energy - 7) / 45, 0, 1)
        local biosynthesis_capacity = clamp(tr.translation * 0.55 + tr.membrane * 0.45, 0, 1)
        local growth = dt * 0.018 * nutrient_factor * energy_factor * biosynthesis_capacity
        if growth > 0 then
            cell.biomass += growth
            cell.stores.C = math.max(0, cell.stores.C - growth * 5.8)
            cell.stores.N = math.max(0, cell.stores.N - growth * 1.8)
            cell.stores.P = math.max(0, cell.stores.P - growth * 0.82)
            cell.stores.S = math.max(0, cell.stores.S - growth * 0.28)
            cell.stores.Fe = math.max(0, cell.stores.Fe - growth * 0.075)
            cell.stores.water = math.max(0, cell.stores.water - growth * 1.15)
            cell.stores.K = math.max(0, cell.stores.K - growth * 0.26)
            cell.stores.Mg = math.max(0, cell.stores.Mg - growth * 0.14)
            cell.stores.Ca = math.max(0, cell.stores.Ca - growth * 0.07)
            cell.stores.Zn = math.max(0, cell.stores.Zn - growth * 0.018)
            cell.stores.amino = math.max(0, cell.stores.amino - growth * 0.72)
            cell.stores.lipid = math.max(0, cell.stores.lipid - growth * 0.36)
            cell.energy = math.max(0, cell.energy - growth * 4.1)
            cell.last_growth = growth
        else
            cell.last_growth = 0
        end

        -- DNA synthesis and septum assembly are separate, protein-dependent cell-cycle
        -- stages. Cell division is not triggered by biomass alone.
        local nucleotide_factor = math.min(clamp(cell.stores.P / 0.12, 0, 1), clamp(cell.stores.N / 0.25, 0, 1), clamp(cell.stores.C / 0.4, 0, 1))
        local replication_rate = tr.replication * energy_factor * nucleotide_factor * (0.012 + cell.dna_integrity * 0.018)
        local replication_increment = 0
        if tr.replication > 0.08 then
            local next_progress = clamp(cell.replication_progress + dt * replication_rate, 0, 1)
            replication_increment = next_progress - cell.replication_progress
            cell.replication_progress = next_progress
            cell.stores.C = math.max(0, cell.stores.C - replication_increment * 0.12)
            cell.stores.N = math.max(0, cell.stores.N - replication_increment * 0.06)
            cell.stores.P = math.max(0, cell.stores.P - replication_increment * 0.08)
            cell.energy = math.max(0, cell.energy - replication_increment * 2.4)
        end
        local septum_rate = tr.division * energy_factor * nutrient_factor * 0.050
        if cell.replication_progress > 0.55 and tr.division > 0.08 then
            local next_septum = clamp(cell.septum_progress + dt * septum_rate, 0, 1)
            local septum_increment = next_septum - cell.septum_progress
            cell.septum_progress = next_septum
            cell.stores.lipid = math.max(0, cell.stores.lipid - septum_increment * 0.06)
            cell.energy = math.max(0, cell.energy - septum_increment * 1.4)
        end
        cell.division_readiness = math.min(cell.replication_progress, cell.septum_progress)
        if cell.biomass >= 1.92 and cell.energy > 22 and nutrient_factor > 0.36
            and cell.replication_progress >= 0.98 and cell.septum_progress >= 0.94 then
            divide_cell(cell)
        end

        -- Stress physiology: temperature and salinity vary spatially, and damage
        -- control depends on the cell's encoded chaperone, membrane and ion-transport traits.
        cell.temperature = world.base_temperature + 5 * math.sin(cell.x / 710) + 3 * math.cos(cell.y / 860)
        local thermal_optimum = 20 + clamp(tr.folding * 7 + tr.membrane * 2, 0, 17)
        local thermal_stress = math.max(0, math.abs(cell.temperature - thermal_optimum) - 9) * 0.00020
        cell.osmotic_stress = math.max(0, world.salinity - 0.42 - tr.osmoregulation * 0.22) * 0.003
        local oxidative_stress = (chem[2] > 72 and 0.0028 or 0.0008) + chem[23] * 0.00005 + cell.ros * 0.001
        local antioxidant_protection = clamp(tr.antioxidant * 0.035, 0, 0.045)
        local bacteriocin_exposure = math.max(0, chem[25] - tr.resistance * 1.2) * 0.0008
        cell.ros = clamp(cell.ros + oxidative_stress * dt - antioxidant_protection * dt * 0.25, 0, 1.5)
        cell.protein_damage = clamp(cell.protein_damage + (cell.ros * 0.0015 + thermal_stress) * dt - tr.folding * 0.00055 * dt, 0, 1)
        cell.pH = clamp(cell.pH + (7.15 - cell.pH) * 0.008 + (fermentation_fraction * glycolytic_flux - aerobic_fraction * glycolytic_flux) * 0.006, 4.2, 9.2)
        cell.membrane_potential = clamp(cell.proton_gradient, 0.05, 1.5)
        local starvation = if cell.energy < 6 then 0.020 else 0
        local ph_stress = math.max(0, math.abs(cell.pH - 7.2) - 0.8) * 0.004
        cell.health = clamp(cell.health + 0.0008 - oxidative_stress * 0.50 - ph_stress - cell.osmotic_stress
            - thermal_stress - bacteriocin_exposure + antioxidant_protection * 0.6 - starvation - cell.protein_damage * 0.0008, 0, 1)
        cell.dna_integrity = clamp(cell.dna_integrity + tr.repair * 0.00010 - 0.000018 - cell.ros * 0.000025 - thermal_stress * 0.02, 0.45, 1)

        -- Chemotaxis uses local nutrient gradients; motility is energetically costly.
        local gx = (idx - 1) % COLS
        local gy = math.floor((idx - 1) / COLS)
        local row = gy * COLS
        local left = world.fields[1][row + math.max(0, gx - 1) + 1]
        local right = world.fields[1][row + math.min(COLS - 1, gx + 1) + 1]
        local up = world.fields[1][math.max(0, gy - 1) * COLS + gx + 1]
        local down = world.fields[1][math.min(ROWS - 1, gy + 1) * COLS + gx + 1]
        local chem_x, chem_y = right - left, down - up
        local gradient_len = math.sqrt(chem_x * chem_x + chem_y * chem_y) + 0.001
        local motility = clamp(tr.motility * 0.12, 0, 0.40)
        local energy_budget = clamp(cell.energy / 65, 0, 1)
        cell.vx += (chem_x / gradient_len * motility * 16 + randf(-1, 1) * 3) * dt * energy_budget
        cell.vy += (chem_y / gradient_len * motility * 16 + randf(-1, 1) * 3) * dt * energy_budget
        local drag = math.max(0, 1 - dt * (0.48 + (1 - motility) * 0.55))
        cell.vx *= drag; cell.vy *= drag
        local max_speed = 9 + tr.motility * 10
        local speed = math.sqrt(cell.vx * cell.vx + cell.vy * cell.vy)
        if speed > max_speed then cell.vx = cell.vx / speed * max_speed; cell.vy = cell.vy / speed * max_speed end
        cell.x = clamp(cell.x + cell.vx * dt, cell_radius(cell), WORLD_W - cell_radius(cell))
        cell.y = clamp(cell.y + cell.vy * dt, cell_radius(cell), WORLD_H - cell_radius(cell))

        if cell.energy <= 0.1 then cell.health -= dt * 0.018 end
        if cell.health <= 0 then
            release_extracellular_dna(cell)
            if selected == cell then selected = nil end
            table.remove(world.cells, i)
            world.total_deaths += 1
        end
    end
    world.population_peak = math.max(world.population_peak, #world.cells)
end

local function diffusion_step()
    for f, definition in FIELDS do
        local current = world.fields[f]
        local target = world.next_fields[f]
        local source = world.sources[f]
        local rate = definition.diffusion
        for y = 0, ROWS - 1 do
            local row = y * COLS
            for x = 0, COLS - 1 do
                local idx = row + x + 1
                local v = current[idx]
                local l = current[row + math.max(0, x - 1) + 1]
                local r = current[row + math.min(COLS - 1, x + 1) + 1]
                local u = current[math.max(0, y - 1) * COLS + x + 1]
                local d = current[math.min(ROWS - 1, y + 1) * COLS + x + 1]
                local lap = l + r + u + d - v * 4
                local regeneration = if f == 2 then 0.015 else if f == 9 then 0.004 else if f >= 24 then 0 else 0.0015
                local decay = if f == 24 then 0.010 elseif f == 25 then 0.035 elseif f == 26 then 0.012 elseif f == 27 then 0.018
                    elseif f == 16 or f == 17 or f == 18 then 0.004 else 0
                target[idx] = clamp(v + lap * rate * 0.20 + source[idx] + regeneration - v * decay, 0, 100)
            end
        end
        world.fields[f], world.next_fields[f] = target, current
    end
end

local function simulate(dt)
    if not world then return end
    world.time += dt
    world.metabolism_accum += dt
    world.diffusion_accum += dt
    local guard = 0
    while world.metabolism_accum >= SIM_STEP and guard < 12 do
        metabolism_step(SIM_STEP)
        world.metabolism_accum -= SIM_STEP
        guard += 1
    end
    guard = 0
    while world.diffusion_accum >= DIFFUSE_STEP and guard < 5 do
        diffusion_step()
        world.diffusion_accum -= DIFFUSE_STEP
        guard += 1
    end
    world.ecology_accum += dt
    guard = 0
    while world.ecology_accum >= 1.0 and guard < 5 do
        ecology_step(1.0)
        world.ecology_accum -= 1.0
        guard += 1
    end
end

local function seed_cell_at(x, y)
    local cell = add_cell(clamp(x, 20, WORLD_W - 20), clamp(y, 20, WORLD_H - 20), 0, nil, 0, 1.0)
    if cell then selected = cell; notify("New founder cell synthesized: genome " .. #cell.dna .. " bp") end
end

local function inject_nutrients(x, y)
    local idx = field_index(x, y)
    local gx, gy = (idx - 1) % COLS, math.floor((idx - 1) / COLS)
    for f = 1, #FIELDS do
        local amount = if f == 1 then 58 elseif f == 2 then 18 elseif f == 9 then 5
            elseif f == 24 or f == 25 or f == 26 or f == 27 then 0
            elseif f == 28 then 12 elseif f == 29 then 6 else 24
        if amount > 0 then
            local field = world.fields[f]
            field[idx] = clamp(field[idx] + amount, 0, 100)
            for oy = -2, 2 do
                for ox = -2, 2 do
                    local xx, yy = gx + ox, gy + oy
                    if xx >= 0 and xx < COLS and yy >= 0 and yy < ROWS then
                        local neighbor = yy * COLS + xx + 1
                        local falloff = 1 / (1 + ox * ox + oy * oy)
                        field[neighbor] = clamp(field[neighbor] + amount * 0.42 * falloff, 0, 100)
                    end
                end
            end
        end
    end
    world.abiotic_events += 1
    notify("Resource pulse injected: carbon, gases, minerals and trace nutrients")
end

local function hit(x, y, w, h, px, py)
    return px >= x and px <= x + w and py >= y and py <= y + h
end

local function add_hit(x, y, w, h, action, value)
    ui_hits[#ui_hits + 1] = { x = x, y = y, w = w, h = h, action = action, value = value }
end

local function button(x, y, w, h, label, action, value, active, small)
    local fill = if active then 0x245c5aff else 0x253047ff
    local border = if active then 0x65e2bdff else 0x43516aff
    gfx.rrect(x, y, w, h, 5, fill)
    gfx.rrect(x + 1, y + 1, w - 2, h - 2, 4, if active then 0x245c5aff else 0x1a2638ff)
    gfx.line(x + 5, y + h - 2, x + w - 5, y + h - 2, 1, border)
    local size = if small then 8 else 8
    local tw, th = gfx.measure(label, size)
    gfx.text(label, x + (w - tw) * 0.5, y + (h - th) * 0.5, size, if active then 0xcffff2ff else 0xe3ebf6ff)
    add_hit(x, y, w, h, action, value)
end

local function panel(x, y, w, h, title_text)
    gfx.rrect(x, y, w, h, 9, 0xc80d1728)
    gfx.rrect(x + 1, y + 1, w - 2, h - 2, 8, 0xe5152032)
    gfx.text(title_text, x + 10, y + 9, 8, 0x8fb0c8ff)
    gfx.line(x + 8, y + 24, x + w - 8, y + 24, 1, 0x314259ff)
end

local function draw_bar(x, y, w, value, max_value, color, label)
    gfx.text(label, x, y, 8, 0xaebed0ff)
    gfx.rrect(x, y + 11, w, 6, 3, 0x26364aff)
    local ratio = clamp(value / max_value, 0, 1)
    if ratio > 0 then gfx.rrect(x, y + 11, math.max(2, w * ratio), 6, 3, color) end
end

local function cell_name(cell)
    return "MICROBE-" .. string.format("%04d", cell.id)
end

local function format_time(seconds)
    local days = math.floor(seconds / 86400)
    local hours = math.floor(seconds / 3600) % 24
    local minutes = math.floor(seconds / 60) % 60
    local secs = math.floor(seconds) % 60
    return string.format("%02d:%02d:%02d  D+%d", hours, minutes, secs, days)
end

local function draw_background()
    gfx.clear(0x07111fff)
    gfx.camera(camera_x, camera_y, camera_zoom)
    gfx.rect(0, 0, WORLD_W, WORLD_H, 0x0a1a2aff)
    local view_w = W / camera_zoom
    local view_h = H / camera_zoom
    local x0 = math.max(0, math.floor((camera_x - view_w * 0.55) / TILE))
    local y0 = math.max(0, math.floor((camera_y - view_h * 0.55) / TILE))
    local x1 = math.min(COLS - 1, math.ceil((camera_x + view_w * 0.55) / TILE))
    local y1 = math.min(ROWS - 1, math.ceil((camera_y + view_h * 0.55) / TILE))
    for gy = y0, y1 do
        for gx = x0, x1 do
            if (gx + gy) % 2 == 0 then
                gfx.rect(gx * TILE, gy * TILE, TILE, TILE, 0x0c2030aa)
            end
        end
    end
    -- A faint environmental grid provides scale without cluttering the map.
    for gx = x0, x1 + 1 do
        gfx.line(gx * TILE, y0 * TILE, gx * TILE, (y1 + 1) * TILE, 1, 0x20344965)
    end
    for gy = y0, y1 + 1 do
        gfx.line(x0 * TILE, gy * TILE, (x1 + 1) * TILE, gy * TILE, 1, 0x20344965)
    end
end

local function draw_environment()
    if overlay_field <= 0 then return end
    local def = FIELDS[overlay_field]
    local current = world.fields[overlay_field]
    local view_w, view_h = W / camera_zoom, H / camera_zoom
    local x0 = math.max(0, math.floor((camera_x - view_w * 0.55) / TILE))
    local y0 = math.max(0, math.floor((camera_y - view_h * 0.55) / TILE))
    local x1 = math.min(COLS - 1, math.ceil((camera_x + view_w * 0.55) / TILE))
    local y1 = math.min(ROWS - 1, math.ceil((camera_y + view_h * 0.55) / TILE))
    for gy = y0, y1 do
        for gx = x0, x1 do
            local v = current[gy * COLS + gx + 1]
            local intensity = clamp(v / 100, 0.04, 0.64)
            local r = math.floor(((def.color // 16777216) % 256) * intensity)
            local g = math.floor(((def.color // 65536) % 256) * intensity)
            local b = math.floor(((def.color // 256) % 256) * intensity)
            gfx.rect(gx * TILE + 2, gy * TILE + 2, TILE - 4, TILE - 4, gfx.rgba(r, g, b, 76))
        end
    end
end

local function draw_sources()
    for _, spot in world.spots do
        if overlay_field == 0 then
            local r = spot.radius * 0.28
            gfx.ring(spot.x, spot.y, r, 1, 0x5da4bb36)
        end
    end
end

local function draw_cell(cell)
    local r = cell_radius(cell)
    local vitality = clamp(cell.health, 0.12, 1)
    local tint = cell.color
    gfx.circle(cell.x, cell.y, r, tint)
    gfx.ring(cell.x, cell.y, r, math.max(1.2, r * 0.15), 0x9cf4dfff)
    gfx.circle(cell.x - r * 0.12, cell.y + r * 0.06, r * 0.58, 0x183c59d8)
    -- Nucleoid: a compact DNA-like double strand.
    for k = 0, 4 do
        local px = cell.x - r * 0.35 + k * r * 0.16
        local py = cell.y + math.sin(k * 1.35 + cell.expression_phase) * r * 0.23
        gfx.circle(px, py, math.max(0.7, r * 0.055), 0x9cf0dfff)
    end
    -- Ribosomes / granules, procedurally distributed around the nucleoid.
    for k = 1, 4 do
        local a = k * 2.399 + cell.expression_phase
        local d = r * (0.38 + (k % 2) * 0.12)
        gfx.circle(cell.x + math.cos(a) * d, cell.y + math.sin(a) * d, math.max(0.75, r * 0.07), 0xe0c98bff)
    end
    if cell.traits.motility > 0.22 then
        local tail_x = cell.x - math.cos(cell.expression_phase) * (r + 3)
        local tail_y = cell.y - math.sin(cell.expression_phase) * (r + 3)
        gfx.line(cell.x, cell.y, tail_x - r * 0.6, tail_y + math.sin(cell.expression_phase * 2) * r * 0.7, 1, 0x9ce7d9aa)
    end
    if selected == cell then
        gfx.ring(cell.x, cell.y, r + 5, 1.5, 0xfff4a2ff)
        gfx.line(cell.x, cell.y - r - 12, cell.x, cell.y - r - 6, 1, 0xfff4a2ff)
    end
    if vitality < 0.55 then
        gfx.ring(cell.x, cell.y, r + 2, 1, 0xf27777cc)
    end
end

local function draw_world_scene()
    draw_background()
    draw_environment()
    draw_sources()
    for _, cell in world.cells do draw_cell(cell) end
    -- World perimeter.
    gfx.line(0, 0, WORLD_W, 0, 5, 0x497a8aff)
    gfx.line(WORLD_W, 0, WORLD_W, WORLD_H, 5, 0x497a8aff)
    gfx.line(WORLD_W, WORLD_H, 0, WORLD_H, 5, 0x497a8aff)
    gfx.line(0, WORLD_H, 0, 0, 5, 0x497a8aff)
    gfx.camera_reset()
end

local function draw_header()
    gfx.rect(0, 0, W, 34, 0xf00b1422)
    gfx.line(0, 33, W, 33, 1, 0x46607aff)
    gfx.text("PRIMORDIA", 12, 8, 16, 0xb6f5e2ff)
    gfx.text("CELLULAR EVOLUTION LAB", 112, 12, 8, 0x8fa9bfff)
    local count = #world.cells
    local header_stats = string.format("%d CELLS  |  %d DIVISIONS  |  %s  |  %d FPS", count, world.total_divisions, format_time(world.time), time.fps())
    local sw = gfx.measure(header_stats, 8)
    gfx.text(header_stats, W - sw - 12, 13, 8, 0xc6d4e3ff)
end

local function draw_left_panel()
    local x, y, w, h = 8, 43, 164, 496
    panel(x, y, w, h, "SIMULATION CONTROL")
    local sy = y + 32
    button(x + 8, sy, 68, 25, paused and "RESUME" or "PAUSE", "pause", nil, paused)
    button(x + 82, sy, 74, 25, "STEP +0.25", "step")
    sy += 32
    button(x + 8, sy, 148, 24, "RATE  " .. tostring(speeds[speed_index]) .. "x", "speed")
    sy += 32
    gfx.text("WORLD TOOLS", x + 9, sy, 8, 0x91b1c9ff)
    sy += 14
    button(x + 8, sy, 46, 24, "SELECT", "tool", "SELECT", tool == "SELECT")
    button(x + 59, sy, 46, 24, "SEED", "tool", "SEED", tool == "SEED")
    button(x + 110, sy, 46, 24, "NUTRI", "tool", "NUTRI", tool == "NUTRI")
    sy += 34
    gfx.text("CHEMICAL MAP OVERLAY", x + 9, sy, 8, 0x91b1c9ff)
    sy += 14
    local first = field_page * 16 + 1
    for slot = 0, 15 do
        local index = first + slot
        if index <= #FIELDS then
            local col = slot % 4
            local row = math.floor(slot / 4)
            local bx = x + 7 + col * 37
            local by = sy + row * 23
            button(bx, by, 34, 19, FIELDS[index].short, "overlay", index, overlay_field == index, true)
        end
    end
    local page_count = math.ceil(#FIELDS / 16)
    button(x + 8, sy + 96, 67, 20, "FIELD <", "field_page", -1, field_page > 0, true)
    button(x + 82, sy + 96, 74, 20, "FIELD >", "field_page", 1, field_page < page_count - 1, true)
    button(x + 8, y + h - 51, 70, 22, "WIPE CELLS", "clear_cells")
    button(x + 84, y + h - 51, 72, 22, "NEW WORLD", "menu")
    gfx.text("Drag to pan | wheel to zoom", x + 10, y + h - 19, 8, 0x7089a0ff)
end

local function draw_cell_tab(x, y, w)
    if not selected then
        gfx.text("NO CELL SELECTED", x + 10, y + 10, 8, 0xf2d28bff)
        gfx.text("Choose SELECT, then tap", x + 10, y + 30, 8, 0xaebed0ff)
        gfx.text("a microorganism in the", x + 10, y + 43, 8, 0xaebed0ff)
        gfx.text("world to inspect its state.", x + 10, y + 56, 8, 0xaebed0ff)
        gfx.text("SEED creates a new founder", x + 10, y + 86, 8, 0x9cdacbff)
        gfx.text("with a variable gene set.", x + 10, y + 99, 8, 0x9cdacbff)
        return
    end
    gfx.text(cell_name(selected), x + 10, y + 8, 8, 0xd9f6edff)
    gfx.text("GEN " .. selected.generation .. "   AGE " .. string.format("%.0fs", selected.age), x + 10, y + 23, 8, 0x91a8beff)
    draw_bar(x + 10, y + 44, w - 20, selected.health * 100, 100, 0x67d9a9ff, "MEMBRANE INTEGRITY")
    draw_bar(x + 10, y + 73, w - 20, selected.energy, 130, 0xffd477ff, "ATP / ENERGY RESERVE")
    draw_bar(x + 10, y + 102, w - 20, selected.biomass, 1.92, 0x76c9ffff, "BIOMASS / DIVISION 1.92")
    gfx.text("INTRACELLULAR STORES", x + 10, y + 135, 8, 0x91b1c9ff)
    local store_rows = {
        { "CARBON", selected.stores.C, 4, 0xffb34aff },
        { "NITROGEN", selected.stores.N, 2, 0x77e6a1ff },
        { "PHOSPHATE", selected.stores.P, 1, 0xbaa2ffff },
        { "SULFUR", selected.stores.S, 0.8, 0xffdc72ff },
        { "IRON", selected.stores.Fe, 0.5, 0xff8b76ff },
    }
    for i, row in store_rows do
        local yy = y + 151 + (i - 1) * 27
        draw_bar(x + 10, yy, w - 20, row[2], row[3], row[4], row[1] .. "  " .. string.format("%.2f", row[2]))
    end
    gfx.text(string.format("K %.2f | Mg %.2f | Ca %.2f | Zn %.3f", selected.stores.K, selected.stores.Mg, selected.stores.Ca, selected.stores.Zn), x + 10, y + 277, 8, 0xbdd2e4ff)
    gfx.text(string.format("pH %.2f | Membrane %.2f | ROS %.2f", selected.pH, selected.membrane_potential, selected.ros), x + 10, y + 294, 8, 0xbdd2e4ff)
    gfx.text("GENOME: " .. #selected.dna .. " bp / " .. #selected.genes .. " genes", x + 10, y + 309, 8, 0xbdd2e4ff)
    gfx.text("PROTEINS: " .. #selected.proteins .. " translated", x + 10, y + 324, 8, 0xbdd2e4ff)
    gfx.text("DIVISIONS: " .. selected.division_count .. "  MUTATIONS: " .. selected.mutation_count, x + 10, y + 339, 8, 0xbdd2e4ff)
    gfx.text(string.format("ATP %.1f | ADP %.1f | NADH %.2f", selected.energy, selected.adp, selected.nadh), x + 10, y + 354, 8, 0xbdd2e4ff)
    gfx.text(string.format("DNA COPY %.0f%% | SEPTUM %.0f%%", selected.replication_progress * 100, selected.septum_progress * 100), x + 10, y + 369, 8, 0xe2c98fff)
    gfx.text("TRAIT SCORES", x + 10, y + 386, 8, 0x91b1c9ff)
    gfx.text(string.format("Transport %.2f | Resp. %.2f", selected.traits.transport, selected.traits.respiration), x + 10, y + 402, 8, 0xd2e0ecff)
    gfx.text(string.format("Repair %.2f | Motility %.2f", selected.traits.repair, selected.traits.motility), x + 10, y + 414, 8, 0xd2e0ecff)
    gfx.text(string.format("Temp %.1f C | osmotic %.3f", selected.temperature, selected.osmotic_stress), x + 10, y + 429, 8, 0xbdd2e4ff)
end

local function count_gc(dna)
    local n = 0
    for i = 1, #dna do
        local b = string.sub(dna, i, i)
        if b == "G" or b == "C" then n += 1 end
    end
    return n / math.max(1, #dna) * 100
end

local function draw_dna_tab(x, y, w)
    if not selected then
        gfx.text("SEED OR SELECT A CELL", x + 10, y + 10, 8, 0xf2d28bff)
        return
    end
    gfx.text("GENOME ARCHITECTURE", x + 10, y + 8, 8, 0xb9e9dcff)
    gfx.text(string.format("Length: %d base pairs", #selected.dna), x + 10, y + 28, 8, 0xe2ebf3ff)
    gfx.text(string.format("GC content: %.1f%%", count_gc(selected.dna)), x + 10, y + 43, 8, 0xe2ebf3ff)
    gfx.text("Genes: " .. #selected.genes .. " | mutation events: " .. selected.mutation_count, x + 10, y + 58, 8, 0xe2ebf3ff)
    gfx.text("GENOME DNA (PROMOTER / OPERATOR / CDS)", x + 10, y + 85, 8, 0x91b1c9ff)
    local start = 1 + inspect_scroll * 378
    for line = 0, 8 do
        local fragment = string.sub(selected.dna, start + line * 42, start + line * 42 + 41)
        if fragment == "" then break end
        gfx.text(string.format("%04d  %s", start + line * 42, fragment), x + 10, y + 103 + line * 17, 8, 0x91d9bfff)
    end
    gfx.text("GENE MAP | PROMOTER / SENSOR", x + 10, y + 272, 8, 0x91b1c9ff)
    for i = 1, math.min(7, #selected.genes) do
        local gene = selected.genes[i]
        local yy = y + 290 + (i - 1) * 16
        gfx.text(string.format("%02d %-14s P%.2f S%02d", i, string.sub(gene.name, 1, 14), gene.promoter, gene.sensor), x + 10, yy, 8, 0xd3dfebff)
    end
    button(x + 10, y + 405, 62, 22, "EARLIER", "dna_scroll", -1)
    button(x + 80, y + 405, 62, 22, "LATER", "dna_scroll", 1)
end

local function draw_protein_tab(x, y, w)
    if not selected then
        gfx.text("SEED OR SELECT A CELL", x + 10, y + 10, 8, 0xf2d28bff)
        return
    end
    gfx.text("PROCEDURAL PROTEOME", x + 10, y + 8, 8, 0xb9e9dcff)
    gfx.text(#selected.proteins .. " translated protein products", x + 10, y + 23, 8, 0x9db1c3ff)
    local start = inspect_scroll * 6 + 1
    for i = start, math.min(#selected.proteins, start + 5) do
        local gene = selected.proteins[i]
        local p = gene.protein
        local yy = y + 49 + (i - start) * 57
        gfx.rrect(x + 7, yy, w - 14, 51, 5, 0x202f42ff)
        gfx.text(string.format("%02d  %s", i, string.sub(gene.name, 1, 24)), x + 13, yy + 6, 8, 0xe0eeeaff)
        gfx.text(string.format("%d aa | %.2f kDa | pI %.1f", p.length, p.estimated_mass_kda, p.pi), x + 13, yy + 20, 8, 0xaec3d5ff)
        gfx.text(string.format("hydro %.2f | cat %.2f | amt %.2f", p.mean_hydropathy, p.catalytic, gene.protein_amount), x + 13, yy + 34, 8, 0x82d9c5ff)
        gfx.text(string.format("mRNA %.2f | %s | AA %s", gene.mrna, string.sub(p.fold, 1, 10), string.sub(p.sequence, 1, 7)), x + 13, yy + 43, 8, 0xb7c9d9ff)
    end
    button(x + 10, y + 405, 62, 22, "PREV", "protein_scroll", -1)
    button(x + 80, y + 405, 62, 22, "NEXT", "protein_scroll", 1)
end

local function draw_chem_tab(x, y, w)
    local cx, cy = if selected then selected.x else camera_x, if selected then selected.y else camera_y
    gfx.text("LOCAL EXTRACELLULAR CHEMISTRY", x + 10, y + 8, 8, 0xb9e9dcff)
    gfx.text(string.format("Sample: %.0f / %.0f", cx, cy), x + 10, y + 23, 8, 0x9db1c3ff)
    local first = inspect_scroll * 13 + 1
    for offset = 0, 12 do
        local index = first + offset
        if index > #FIELDS then break end
        local field = FIELDS[index]
        local value = field_sample(cx, cy, index)
        local yy = y + 42 + offset * 27
        gfx.text(string.sub(field.name, 1, 17), x + 10, yy, 8, field.color)
        gfx.text(string.format("%.1f", value), x + w - 37, yy, 8, 0xe1ebf3ff)
        gfx.rrect(x + 10, yy + 11, w - 20, 4, 2, 0x29384aff)
        gfx.rrect(x + 10, yy + 11, math.max(1, (w - 20) * value / 100), 4, 2, field.color)
    end
    button(x + 10, y + 405, 62, 22, "PREV", "chem_scroll", -1)
    button(x + 80, y + 405, 62, 22, "NEXT", "chem_scroll", 1)
    gfx.text("Normalized concentrations | page " .. tostring(inspect_scroll + 1), x + 10, y + 432, 8, 0x879cb0ff)
end

local function draw_right_panel()
    local x, y, w, h = W - 180, 43, 172, 496
    panel(x, y, w, h, "CELL INSPECTOR")
    local tabs = { "CELL", "DNA", "PROT", "CHEM" }
    local tab_actions = { "CELL", "DNA", "PROTEINS", "CHEM" }
    for i, tab in tabs do
        button(x + 8 + (i - 1) * 39, y + 30, 36, 21, tab, "tab", tab_actions[i], selected_tab == tab_actions[i], true)
    end
    local cy = y + 61
    if selected_tab == "DNA" then draw_dna_tab(x, cy, w)
    elseif selected_tab == "PROTEINS" then draw_protein_tab(x, cy, w)
    elseif selected_tab == "CHEM" then draw_chem_tab(x, cy, w)
    else draw_cell_tab(x, cy, w) end
end

local function draw_bottom_bar()
    local x, y, w = 180, H - 51, W - 360
    gfx.rrect(x, y, w, 42, 7, 0xd30d1728)
    gfx.text("SELECT", x + 10, y + 6, 8, 0xf4e1a9ff)
    gfx.text("tap a cell", x + 10, y + 21, 8, 0x99adbfFF)
    gfx.text("SEED", x + 96, y + 6, 8, 0xa6f2d9ff)
    gfx.text("founder", x + 96, y + 21, 8, 0x99adbfFF)
    gfx.text("NUTRI", x + 190, y + 6, 8, 0xf3c985ff)
    gfx.text("inject resources", x + 190, y + 21, 8, 0x99adbfFF)
    gfx.text("WORLD", x + 315, y + 6, 8, 0x9fc9f2ff)
    gfx.text(string.format("%d x %d units", WORLD_W, WORLD_H), x + 315, y + 21, 8, 0x99adbfFF)
    gfx.text("DNA -> RNA -> PROTEIN -> METABOLISM -> DIVISION", x + 440, y + 15, 8, 0x85bbaaFF)
end

local function draw_sim()
    W, H = gfx.size()
    ui_hits = {}
    draw_world_scene()
    draw_header()
    draw_left_panel()
    draw_right_panel()
    draw_bottom_bar()
    if paused then
        gfx.rrect(W * 0.5 - 46, 40, 92, 18, 5, 0xb3472532)
        gfx.text("SIM PAUSED", W * 0.5 - 34, 45, 8, 0xffd5a7ff)
    end
    if overlay_field > 0 then
        local text = FIELDS[overlay_field].name .. " FIELD"
        gfx.rrect(W * 0.5 - 52, 42, 104, 18, 5, 0xc4142637)
        gfx.text(text, W * 0.5 - gfx.measure(text, 8) * 0.5, 47, 8, FIELDS[overlay_field].color)
    end
    if toast_left > 0 then
        local tw = gfx.measure(toast, 8)
        gfx.rrect((W - tw) * 0.5 - 12, H - 78, tw + 24, 20, 6, 0xe51b3446)
        gfx.text(toast, (W - tw) * 0.5, H - 72, 8, 0xe9f5f0ff)
    end
end

local function draw_menu_button(x, y, w, h, title_text, subtitle, action, value, accent)
    gfx.rrect(x, y, w, h, 8, 0xd719293b)
    gfx.rrect(x + 2, y + 2, w - 4, h - 4, 6, 0xe51c3044)
    gfx.rect(x + 3, y + 7, 3, h - 14, accent)
    gfx.text(title_text, x + 16, y + 13, 8, 0xf0f6f8ff)
    gfx.text(subtitle, x + 16, y + 31, 8, 0xa7bdcbff)
    add_hit(x, y, w, h, action, value)
end

local function draw_menu()
    W, H = gfx.size()
    ui_hits = {}
    gfx.clear(0x07111fff)
    for i = 0, 7 do
        gfx.rect(0, i * H / 8, W, H / 8 + 1, gfx.rgba(7 + i * 2, 18 + i * 3, 31 + i * 4))
    end
    -- Decorative molecular rings and a large cell silhouette.
    for i = 1, 13 do
        local x = 60 + (i * 79) % (W - 120)
        local y = 52 + (i * 47) % (H - 110)
        gfx.ring(x, y, 5 + (i % 4) * 3, 1, 0x4caeaa45)
        gfx.circle(x + 13, y - 8, 1.7, 0x88e6d9aa)
    end
    gfx.circle(W * 0.5, 165, 82, 0x164e69ff)
    gfx.ring(W * 0.5, 165, 84, 4, 0x79e4cbff)
    gfx.circle(W * 0.5 - 10, 166, 42, 0x1e7890ff)
    for i = 1, 7 do
        local a = i * 0.88
        gfx.circle(W * 0.5 + math.cos(a) * (35 + i % 2 * 12), 165 + math.sin(a) * 34, 3, 0xf0cf8dff)
    end
    local title = "PRIMORDIA"
    gfx.text(title, (W - gfx.measure(title, 24)) * 0.5, 270, 24, 0xc5f4e6ff)
    local subtitle = "A PROCEDURAL CELLULAR EVOLUTION SANDBOX"
    gfx.text(subtitle, (W - gfx.measure(subtitle, 8)) * 0.5, 300, 8, 0x9cb8caff)
    gfx.text("GENE REGULATION / REDOX METABOLISM / ECOLOGY / NATURAL SELECTION", (W - gfx.measure("GENE REGULATION / REDOX METABOLISM / ECOLOGY / NATURAL SELECTION", 8)) * 0.5, 318, 8, 0x739bb0ff)
    local bx, bw, bh, gap = W * 0.5 - 152, 304, 44, 8
    draw_menu_button(bx, 348, bw, bh, "START FROM SCRATCH", "A vast abiotic ocean. No cells, no inherited life.", "start", "empty", 0x6ca8ffff)
    draw_menu_button(bx, 348 + bh + gap, bw, bh, "SEED AN ASEXUAL CELL", "One founder with a variable genome and regulated protein expression.", "start", "founder", 0x60e0bdff)
    draw_menu_button(bx, 348 + (bh + gap) * 2, bw, bh, "RICH MICROBIAL SOUP", "Eight founders in a nutrient-rich primordial sea.", "start", "rich", 0xffd17cff)
    draw_menu_button(bx, 348 + (bh + gap) * 3, bw, bh, "SULFUR-RICH VENT WORLD", "Low oxygen, high sulfide, alternative energy niche.", "start", "vent", 0xffd77fff)
    gfx.text("Huge world: 4,608 x 3,456 units  |  29 chemical fields  |  evolving proteomes", (W - gfx.measure("Huge world: 4,608 x 3,456 units  |  29 chemical fields  |  evolving proteomes", 8)) * 0.5, H - 27, 8, 0x7593a8ff)
end

local function dispatch(action, value)
    if action == "start" then
        if value == "empty" then initialize_world("balanced", 0)
        elseif value == "rich" then initialize_world("rich", 8)
        elseif value == "vent" then initialize_world("vent", 1)
        else initialize_world("balanced", 1) end
    elseif action == "pause" then
        paused = not paused
        notify(paused and "Simulation paused" or "Simulation running")
    elseif action == "step" then
        if paused then simulate(SIM_STEP) else notify("Pause the simulation before stepping one interval") end
    elseif action == "speed" then
        speed_index = speed_index % #speeds + 1
        notify("Simulation rate: " .. tostring(speeds[speed_index]) .. "x")
    elseif action == "tool" then
        tool = value
        notify("World tool: " .. tool)
    elseif action == "overlay" then
        overlay_field = if overlay_field == value then 0 else value
    elseif action == "field_page" then
        field_page = clamp(field_page + value, 0, math.max(0, math.ceil(#FIELDS / 16) - 1))
    elseif action == "chem_scroll" then
        inspect_scroll = clamp(inspect_scroll + value, 0, math.max(0, math.ceil(#FIELDS / 13) - 1))
    elseif action == "tab" then
        selected_tab = value
        inspect_scroll = 0
    elseif action == "dna_scroll" then
        local max_page = if selected then math.max(0, math.ceil(#selected.dna / 378) - 1) else 0
        inspect_scroll = clamp(inspect_scroll + value, 0, max_page)
    elseif action == "protein_scroll" then
        local max_page = if selected then math.max(0, math.ceil(#selected.proteins / 6) - 1) else 0
        inspect_scroll = clamp(inspect_scroll + value, 0, max_page)
    elseif action == "clear_cells" then
        world.cells = {}
        selected = nil
        notify("All cells removed. Chemistry continues to evolve.")
    elseif action == "menu" then
        state = "menu"
        world = nil
    end
end

local game = {}

function game.load()
    W, H = gfx.size()
    math.randomseed(math.floor(time.now() * 100000) + 87531)
    notify("PRIMORDIA online")
end

function game.resize()
    W, H = gfx.size()
end

function game.pointer(phase, id, x, y)
    if phase == "down" then
        for i = #ui_hits, 1, -1 do
            local b = ui_hits[i]
            if hit(b.x, b.y, b.w, b.h, x, y) then
                dispatch(b.action, b.value)
                return
            end
        end
        if state == "sim" then
            local wx = (x - W * 0.5) / camera_zoom + camera_x
            local wy = (y - H * 0.5) / camera_zoom + camera_y
            if tool == "SEED" then
                seed_cell_at(wx, wy)
            elseif tool == "NUTRI" then
                inject_nutrients(wx, wy)
            else
                active_touches[id] = { x = x, y = y }
                local touch_list = {}
                for touch_id, point in active_touches do
                    touch_list[#touch_list + 1] = { id = touch_id, x = point.x, y = point.y }
                end
                if #touch_list >= 2 then
                    local a, b = touch_list[1], touch_list[2]
                    pinch_distance = math.max(1, math.sqrt(distance2(a.x, a.y, b.x, b.y)))
                    pinch_zoom = camera_zoom
                    dragging = nil
                    return
                end
                local best, best_d2 = nil, 26 * 26 / (camera_zoom * camera_zoom)
                for _, cell in world.cells do
                    local d2 = distance2(wx, wy, cell.x, cell.y)
                    local limit = (cell_radius(cell) + 12 / camera_zoom) ^ 2
                    if d2 < best_d2 and d2 < limit then best, best_d2 = cell, d2 end
                end
                selected = best
                if selected then selected_tab = "CELL" end
                dragging = { id = id, x = x, y = y }
            end
        end
    elseif phase == "move" then
        if active_touches[id] then
            active_touches[id] = { x = x, y = y }
            local touch_list = {}
            for touch_id, point in active_touches do
                touch_list[#touch_list + 1] = { id = touch_id, x = point.x, y = point.y }
            end
            if #touch_list >= 2 and pinch_distance and pinch_zoom then
                local a, b = touch_list[1], touch_list[2]
                local current_distance = math.max(1, math.sqrt(distance2(a.x, a.y, b.x, b.y)))
                camera_zoom = clamp(pinch_zoom * current_distance / pinch_distance, 0.12, 1.25)
                dragging = nil
            elseif dragging and dragging.id == id then
                local dx, dy = x - dragging.x, y - dragging.y
                camera_x = clamp(camera_x - dx / camera_zoom, W / (2 * camera_zoom) * 0.35, WORLD_W - W / (2 * camera_zoom) * 0.35)
                camera_y = clamp(camera_y - dy / camera_zoom, H / (2 * camera_zoom) * 0.35, WORLD_H - H / (2 * camera_zoom) * 0.35)
                dragging.x, dragging.y = x, y
            end
        end
    else
        active_touches[id] = nil
        local remaining_id, remaining_point = nil, nil
        local count = 0
        for touch_id, point in active_touches do
            count += 1
            remaining_id, remaining_point = touch_id, point
        end
        if count < 2 then
            pinch_distance, pinch_zoom = nil, nil
        end
        if count == 1 and remaining_point then
            dragging = { id = remaining_id, x = remaining_point.x, y = remaining_point.y }
        else
            dragging = nil
        end
    end
end

function game.key(name, down)
    if not down then return end
    if name == "escape" then
        if state == "sim" then state = "menu"; world = nil else engine.quit() end
    elseif state == "sim" then
        if name == "space" then paused = not paused
        elseif name == "1" then speed_index = 1
        elseif name == "2" then speed_index = 2
        elseif name == "3" then speed_index = 3
        elseif name == "4" then speed_index = 4
        elseif name == "5" then speed_index = 5
        elseif name == "e" then overlay_field = overlay_field % #FIELDS + 1
        elseif name == "q" then overlay_field = 0
        elseif name == "s" then tool = "SELECT"
        elseif name == "b" then tool = "SEED"
        elseif name == "n" then tool = "NUTRI"
        elseif name == "left" then camera_x -= 90 / camera_zoom
        elseif name == "right" then camera_x += 90 / camera_zoom
        elseif name == "up" then camera_y -= 90 / camera_zoom
        elseif name == "down" then camera_y += 90 / camera_zoom
        elseif name == "tab" then
            local tabs = { "CELL", "DNA", "PROTEINS", "CHEM" }
            local index = 1
            for i, tab in tabs do if selected_tab == tab then index = i end end
            selected_tab = tabs[index % #tabs + 1]
        end
    end
end

function game.update(dt)
    W, H = gfx.size()
    local wx, wy = input.wheel()
    if state == "sim" and wy ~= 0 then
        camera_zoom = clamp(camera_zoom * (wy > 0 and 1.12 or 0.89), 0.12, 1.25)
    end
    if state == "sim" and not paused then
        simulate(math.min(dt, 0.05) * speeds[speed_index])
    end
    if toast_left > 0 then toast_left = math.max(0, toast_left - dt) end
end

function game.draw()
    if state == "menu" then
        draw_menu()
    elseif world then
        draw_sim()
    else
        gfx.clear(0x07111fff)
    end
end

return game
