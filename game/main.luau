--!strict
-- PRIMORDIA v8: regulated gene networks, ribosome/tRNA kinetics, checkpoints, and evolving endosymbiotic organelles.
-- The chemistry is a coarse-grained field model; genes/proteins are procedural.

engine.config({
    title = "PRIMORDIA v8 | cellular systems and endosymbiotic evolution",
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


local FIELDS = require("catalog/fields")
local ROLE_CATALOG = require("catalog/roles")
local FUNCTION_FAMILIES = require("catalog/protein_families")
local REACTION_NETWORK = require("catalog/reactions")
local SpatialHash = require("perf/spatial_hash")
local CooperativeScheduler = require("perf/scheduler")
local Molecular = require("cell/molecular")
local ReactionEngine = require("sim/reaction_engine")
local Membrane = require("cell/membrane")
local Species = require("sim/species")
local Predation = require("sim/predation")
local Biofilm = require("sim/biofilm")
local Organelles = require("cell/organelles")
local RegulatoryNetwork = require("sim/regulatory_network")
local Translation = require("sim/translation")
local CellCycle = require("sim/cell_cycle")
local MembranePhysiology = require("cell/membrane_physiology")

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

local AA_CODON = {
    A = "GCT", R = "CGT", N = "AAT", D = "GAT", C = "TGT",
    Q = "CAA", E = "GAA", G = "GGT", H = "CAT", I = "ATT",
    L = "CTG", K = "AAA", M = "ATG", F = "TTT", P = "CCT",
    S = "TCT", T = "ACT", W = "TGG", Y = "TAT", V = "GTT",
}
local AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
local HYDROPHOBIC_AA = "AVILMFWY"
local BASIC_AA = "KRH"
local ACIDIC_AA = "DE"
local POCKET_POOLS = {
    hydrophobic = "AVILMFG", basic = "RKHQGVI", acidic = "DEEEVLI", metal = "HCDILVD", neutral = "GSTNQVI", dna = "RKRQGVI",
}


local FAMILY_BY_ROLE, FAMILY_BY_TRAIT = {}, {}
for _, family in FUNCTION_FAMILIES do
    FAMILY_BY_ROLE[family.role] = family
    FAMILY_BY_TRAIT[family.trait] = family
end

local TRANSPORT_TRAITS = {
    glucose=true, nitrogen=true, phosphate=true, sulfur=true, iron=true,
    potassium=true, magnesium=true, calcium=true, zinc=true, bicarbonate=true,
}
local CORE_TRAITS = {
    replication=true, repair=true, transcription=true, translation=true,
    membrane=true, glycolysis=true, division=true, folding=true,
}

local function encode_protein(sequence)
    local codons = { "ATG" }
    for i = 2, #sequence do
        local aa = string.sub(sequence, i, i)
        codons[#codons + 1] = AA_CODON[aa] or "GCT"
    end
    codons[#codons + 1] = "TAA"
    return table.concat(codons)
end

local function random_pocket_residue(pool)
    local index = math.random(1, #pool)
    return string.sub(pool, index, index)
end

local function designed_protein_sequence(role)
    local family = FAMILY_BY_ROLE[role]
    local length = math.random(58, 82)
    local residues = {}
    residues[1] = "M"
    for i = 2, length do
        residues[i] = random_pocket_residue(AA_ALPHABET)
    end
    if family then
        local start = math.random(19, 25)
        for j = 1, #family.motif do
            residues[start + j - 1] = string.sub(family.motif, j, j)
        end
        local pool = POCKET_POOLS[family.pocket] or POCKET_POOLS.neutral
        for j = 1, 7 do
            residues[start + #family.motif + j - 1] = random_pocket_residue(pool)
        end
    end
    return table.concat(residues)
end

local function motif_match(sequence, motif)
    if #sequence < #motif then return 0, 1 end
    local best, best_start = 0, 1
    for start = 1, #sequence - #motif + 1 do
        local matches = 0
        for j = 1, #motif do
            if string.sub(sequence, start + j - 1, start + j - 1) == string.sub(motif, j, j) then
                matches += 1
            end
        end
        if matches > best then best, best_start = matches, start end
        if best == #motif then break end
    end
    return best / #motif, best_start
end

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
local scheduler = CooperativeScheduler.new(8)
local queued_simulation_dt = 0
local cell_grid = SpatialHash.new(192)
local dna_grid = SpatialHash.new(192)
local draw_candidates = {}
local hit_candidates = {}
local neighbor_candidates = {}
local transfer_candidates = {}
local dna_candidates = {}
local transferable_genes = {}
local visible_cell_count = 0
local culled_cell_count = 0
local microscope_mode = false
local microscope_zoom = 1.0
local microscope_pan_x, microscope_pan_y = 0, 0
local species_page = 0
local species_rows = {}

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
    local scale = cell.size_scale or 1
    return clamp((6.2 + math.sqrt(math.max(0.1, cell.biomass)) * 3.1) * scale, 7, 28)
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

local function operator_sensor(sequence)
    local triplet = string.sub(sequence, 1, 3)
    return (codon_index(triplet) % #FIELDS) + 1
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

local function protein_profile(sequence)
    local n = math.max(1, #sequence)
    local hydrophobic, charged, positive, negative, gly_pro = 0, 0, 0, 0, 0
    local aromatic, aliphatic, estimated_mass = 0, 0, 0
    local instability, catalytic_residues, metal_residues = 0, 0, 0
    local kd = { A = 1.8, R = -4.5, N = -3.5, D = -3.5, C = 2.5, Q = -3.5, E = -3.5, G = -0.4, H = -3.2, I = 4.5, L = 3.8, K = -3.9, M = 1.9, F = 2.8, P = -1.6, S = -0.8, T = -0.7, W = -0.9, Y = -1.3, V = 4.2 }
    local mass = { A = 89, R = 174, N = 132, D = 133, C = 121, Q = 146, E = 147, G = 75, H = 155, I = 131, L = 131, K = 146, M = 149, F = 165, P = 115, S = 105, T = 119, W = 204, Y = 181, V = 117 }
    for i = 1, #sequence do
        local aa = string.sub(sequence, i, i)
        if string.find(HYDROPHOBIC_AA, aa, 1, true) then hydrophobic += 1 end
        if string.find("KRHDE", aa, 1, true) then charged += 1 end
        if string.find(BASIC_AA, aa, 1, true) then positive += 1 end
        if string.find(ACIDIC_AA, aa, 1, true) then negative += 1 end
        if string.find("GP", aa, 1, true) then gly_pro += 1 end
        if string.find("FWY", aa, 1, true) then aromatic += 1 end
        if string.find("AVIL", aa, 1, true) then aliphatic += 1 end
        if string.find("HSDECK", aa, 1, true) then catalytic_residues += 1 end
        if string.find("HCD", aa, 1, true) then metal_residues += 1 end
        estimated_mass += mass[aa] or 110
        if i > 1 then
            if aa == "P" or aa == "G" then instability += 1.4
            elseif string.find("DEKR", aa, 1, true) then instability += 0.6 end
        end
    end
    local h = hydrophobic / n
    local mean_hydropathy = 0
    for i = 1, #sequence do mean_hydropathy += kd[string.sub(sequence, i, i)] or 0 end
    mean_hydropathy /= n
    local c = charged / n
    local stability = clamp(0.42 + (1 - math.abs(h - 0.42)) * 0.28 + c * 0.14 - gly_pro / n * 0.10, 0.18, 0.96)
    local catalytic = clamp(0.10 + (catalytic_residues / n) * 1.35 + c * 0.22 + math.min(0.10, n / 900), 0.08, 0.92)
    local fold = if h > 0.52 then "MEMBRANE / HYDROPHOBIC" elseif gly_pro / n > 0.19 then "FLEXIBLE / DISORDERED" elseif c > 0.25 then "CHARGED GLOBULAR" else "COMPACT GLOBULAR"
    local pi = clamp(7 + (positive - negative) * 0.19, 3.2, 10.8)
    local structure = if #sequence > 86 and h > 0.38 then "alpha/beta domain" elseif h < 0.3 then "soluble coil" else "mixed alpha helix"

    local function pocket_features(start_index, motif_length)
        local first = start_index + motif_length
        local last = math.min(#sequence, first + 6)
        local count, pocket_h, pocket_pos, pocket_neg, pocket_metal = 0, 0, 0, 0, 0
        for i = first, last do
            local aa = string.sub(sequence, i, i)
            count += 1
            if string.find(HYDROPHOBIC_AA, aa, 1, true) then pocket_h += 1 end
            if string.find(BASIC_AA, aa, 1, true) then pocket_pos += 1 end
            if string.find(ACIDIC_AA, aa, 1, true) then pocket_neg += 1 end
            if string.find("HCD", aa, 1, true) then pocket_metal += 1 end
        end
        count = math.max(1, count)
        return pocket_h / count, (pocket_pos - pocket_neg) / count, pocket_metal / count
    end

    local function pocket_target_score(family, pocket_h, pocket_charge, pocket_metal)
        local target_h, target_charge, target_metal = 0.35, 0, 0.25
        if family.pocket == "hydrophobic" then target_h, target_charge, target_metal = 0.72, 0, 0.05
        elseif family.pocket == "basic" then target_h, target_charge, target_metal = 0.25, 0.42, 0.08
        elseif family.pocket == "acidic" then target_h, target_charge, target_metal = 0.26, -0.40, 0.14
        elseif family.pocket == "metal" then target_h, target_charge, target_metal = 0.40, -0.02, 0.55
        elseif family.pocket == "dna" then target_h, target_charge, target_metal = 0.22, 0.45, 0.10
        elseif family.pocket == "neutral" then target_h, target_charge, target_metal = 0.28, 0, 0.10 end
        local deviation = math.abs(pocket_h - target_h) * 0.85
            + math.abs(pocket_charge - target_charge) * 0.62
            + math.abs(pocket_metal - target_metal) * 0.45
        return clamp(1 - deviation, 0, 1)
    end

    local function_scores, km_factors, motif_scores = {}, {}, {}
    local dominant_family, dominant_score = "Unclassified protein", 0
    local dominant_pocket = { hydrophobicity = 0, charge = 0, metal_affinity = 0 }
    for _, family in FUNCTION_FAMILIES do
        local match, start_index = motif_match(sequence, family.motif)
        local pocket_h, pocket_charge, pocket_metal = pocket_features(start_index, #family.motif)
        local pocket_score = pocket_target_score(family, pocket_h, pocket_charge, pocket_metal)
        -- One changed active-site residue leaves partial promiscuous activity;
        -- two or more mismatches usually destroy the predicted function.
        local motif_activity = clamp((match - 0.24) / 0.76, 0, 1)
        local score = motif_activity * (0.52 + pocket_score * 0.48) * clamp(stability / 0.72, 0.35, 1.15)
        function_scores[family.trait] = score
        motif_scores[family.trait] = match
        km_factors[family.trait] = clamp(1.42 - pocket_score * 0.72, 0.58, 1.45)
        if score > dominant_score then
            dominant_score = score
            dominant_family = family.label
            dominant_pocket = { hydrophobicity = pocket_h, charge = pocket_charge, metal_affinity = pocket_metal }
        end
    end
    local confidence = clamp(dominant_score, 0, 1)
    if confidence < 0.28 then dominant_family = "Unclassified / weakly active" end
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
        estimated_mass_kda = math.max(0.01, (estimated_mass - 18 * math.max(0, n - 1)) / 1000),
        aromaticity = aromatic / n,
        aliphatic_index = aliphatic / n * 100,
        mean_hydropathy = mean_hydropathy,
        instability_proxy = instability / n,
        catalytic_residue_fraction = catalytic_residues / n,
        metal_residue_fraction = metal_residues / n,
        kcat_scale = clamp(0.48 + catalytic * 0.95, 0.45, 1.40),
        function_scores = function_scores,
        motif_scores = motif_scores,
        km_factors = km_factors,
        predicted_function = dominant_family,
        function_confidence = confidence,
        binding_pocket = dominant_pocket,
    }
end

local function make_gene(spec, dna)
    local coding = dna or encode_protein(designed_protein_sequence(spec[2]))
    local amino = translate(coding)
    local protein = protein_profile(amino)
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
    local sensor = operator_sensor(operator_dna)
    return {
        name = spec[1], role = spec[2], description = spec[3],
        promoter_dna = promoter_dna,
        operator_dna = operator_dna,
        dna = coding,
        promoter = promoter_score(promoter_dna),
        expression = randf(0.30, 0.90),
        sensor = sensor,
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
    -- Keep scratch maps attached to the cell. Expression refreshes this every
    -- half simulation-second; reusing maps avoids thousands of short-lived tables
    -- during large-population runs.
    local traits = cell.traits or {}
    for _, family in FUNCTION_FAMILIES do traits[family.trait] = 0 end
    traits.transport = 0

    local proteins = cell.proteins or {}
    table.clear(proteins)
    local kinetic_weight = cell._kinetic_weight or {}
    local km_weight = cell._km_weight or {}
    for _, family in FUNCTION_FAMILIES do
        kinetic_weight[family.trait] = 0
        km_weight[family.trait] = 0
    end

    for _, gene in cell.genes do
        local p = gene.protein
        local abundance = clamp(gene.protein_amount or 0.4, 0, 3.0)
        local folded_fraction = clamp((p.stability - 0.18) / 0.78, 0.08, 1)
            * clamp(1 - (cell.protein_damage or 0) * 0.72, 0.12, 1)
        local base_activity = folded_fraction * (0.22 + p.catalytic * 0.82)
            * gene.promoter * gene.expression * (0.24 + abundance) * p.kcat_scale * 2.25
        for _, family in FUNCTION_FAMILIES do
            local sequence_score = p.function_scores[family.trait] or 0
            local activity = base_activity * sequence_score
            if activity > 0 then
                traits[family.trait] += activity
                kinetic_weight[family.trait] += activity
                km_weight[family.trait] += (p.km_factors[family.trait] or 1) * activity
            end
        end
        proteins[#proteins + 1] = gene
    end

    for key, value in traits do
        if key ~= "transport" then traits[key] = math.min(4.0, value) end
    end
    local kinetics = cell.kinetics or {}
    for trait, family in FAMILY_BY_TRAIT do
        local weight = kinetic_weight[trait]
        local item = kinetics[trait]
        if item == nil then
            item = {}
            kinetics[trait] = item
        end
        item.km_factor = if weight > 0.0001 then km_weight[trait] / weight else 1.0
        item.km = family.km
        item.turnover = clamp(0.45 + (traits[trait] or 0) * 0.72, 0.25, 2.5)
        item.ph_optimum = family.ph
    end
    local transport_total = 0
    for trait in TRANSPORT_TRAITS do transport_total += traits[trait] or 0 end
    traits.transport = math.min(4.0, transport_total)
    -- Phagotrophs need a larger cell-volume budget for flexible surface area and food vacuoles.
    cell.size_scale = clamp(1 + clamp((traits.phagocytosis or 0) / 1.6, 0, 1) * 0.42
        + clamp((traits.membrane_remodeling or 0) / 1.6, 0, 1) * 0.18, 1, 1.62)
    cell.traits = traits
    cell.proteins = proteins
    cell.kinetics = kinetics
    cell._kinetic_weight = kinetic_weight
    cell._km_weight = km_weight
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

local function make_predatory_genome()
    local genes = make_genome()
    local by_role = {}
    for _, spec in ROLE_CATALOG do by_role[spec[2]] = spec end
    for _, role in { "phagocytosis", "membrane_remodeling", "lysosomal_digestion", "adhesion", "biofilm_matrix",
        "symbiosis_retention", "organelle_import", "organelle_division", "phagosome_maturation" } do
        local spec = by_role[role]
        if spec then
            local gene = make_gene(spec)
            gene.expression = 0.96
            gene.protein_amount = 1.05
            gene.promoter = math.max(gene.promoter, 1.08)
            genes[#genes + 1] = gene
        end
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
            gene.sensor = operator_sensor(operator_dna)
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
        genome_revision = 0,
        genes = genes or make_genome(),
        stores = { C = 2.4, N = 1.0, P = 0.6, S = 0.4, Fe = 0.2, water = 2.0, K = 0.6, Mg = 0.35, Ca = 0.25, Zn = 0.08, amino = 0.35, lipid = 0.25 },
        pH = randf(6.7, 7.5), membrane_potential = randf(0.65, 0.95),
        ros = 0.04, protein_damage = 0.02, ribosome_capacity = randf(0.75, 1.1),
        protein_pool = 0, division_readiness = 0,
        replication_progress = 0, septum_progress = 0,
        adp = 18, nadh = 0.45, nadplus = 1.55, proton_gradient = randf(0.55, 0.85),
        metabolites = {
            glucose6P = 0.02, pyruvate = 0.14, lactate = 0.02, acetate = 0.03, acetylCoA = 0.02,
            succinate = 0.015, malate = 0.015, formate = 0.01, glycerol = 0.01,
            ethanol = 0.005, acetaldehyde = 0.002, ribose = 0.01, glutamate = 0.02,
            urea = 0.005, CO2 = 0.04, ammonium = 0,
            citrate = 0.004, isocitrate = 0.003, alphaKetoglutarate = 0.004,
            fumarate = 0.003, oxaloacetate = 0.003,
        },
        nadph = 0.55, nadp = 1.45, fad = 0.85, fadh2 = 0.15,
        coa = 0.65, gtp = 0.55, glutathione = 0.72, oxidized_glutathione = 0.18,
        nucleotide_pool = 0.85, proteome_clock = 0,
        last_reactions = {}, reaction_total = 0,
        chemistry = table.create(#FIELDS, 0),
        temperature = 24, osmotic_stress = 0,
        plasmid_count = 0,
        color = gfx.hsv(randf(0.35, 0.58), randf(0.50, 0.75), randf(0.78, 0.98)),
        expression_phase = randf(0, PI * 2),
        last_growth = 0,
        alive = true,
        food_vacuoles = {},
        digestion_flux = 0,
        matrix_coat = 0,
        surface_drag = 0,
        engulfing = nil,
        being_engulfed_by = nil,
        predation_cooldown = randf(1, 4),
    }
    world.next_id += 1
    cell.dna = genome_dna(cell.genes)
    cell.plasmid_count = 0
    for _, gene in cell.genes do
        if gene.is_plasmid then cell.plasmid_count += 1 end
    end
    build_proteome(cell)
    Membrane.ensure(cell)
    Organelles.initialize(cell)
    Translation.initialize(cell)
    MembranePhysiology.initialize(cell)
    RegulatoryNetwork.compile(cell)
    CellCycle.initialize(cell)
    return cell
end

local function add_cell(x, y, generation, genes, mutation_count, biomass, parent_species_id)
    if #world.cells >= MAX_CELLS then
        notify("Population limit reached: " .. MAX_CELLS)
        return nil
    end
    local cell = make_cell(x, y, generation, genes, mutation_count, biomass)
    cell.parent_species_id = parent_species_id
    world.cells[#world.cells + 1] = cell
    cell_grid:insert(cell)
    if world.species_manager then
        local species_record, newly_formed = world.species_manager:register(cell)
        if species_record then
            -- Species color is stable across the lineage, so the map and registry agree.
            cell.color = gfx.hsv((species_record.id * 0.137) % 1, 0.58, 0.95)
        end
        if newly_formed then
            world.total_speciation_events = (world.total_speciation_events or 0) + 1
        end
    end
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

local function field_take_at(idx, field, amount)
    local values = world.fields[field]
    local value = values[idx]
    local taken = math.min(value, amount)
    values[idx] = value - taken
    return taken
end

local function generate_environment(kind)
    local env = {
        fields = {}, next_fields = {}, sources = {},
        spots = {}, cells = {}, next_id = 1,
        time = 0, metabolism_accum = 0, diffusion_accum = 0,
        environmental_ph = 7.1, total_protein_synthesized = 0, total_atp_generated = 0,
        total_born = 0, total_divisions = 0, total_deaths = 0,
        total_predations = 0, total_endosymbioses = 0, total_speciation_events = 0,
        mutations_total = 0, population_peak = 0,
        abiotic_events = 0,
        dna_pool = {}, ecology_accum = 0,
        species_manager = Species.new(FUNCTION_FAMILIES),
        base_temperature = if kind == "vent" then 43 else if kind == "rich" then 27 else 22,
        salinity = if kind == "vent" then 0.72 else 0.48,
    }
    local multipliers = if kind == "rich" then { 1.9, 1.2, 1.7, 1.5, 1.4, 1.5, 1.6, 1.0, 1.0, 1.6, 1.4, 1.3, 1.5, 1.1, 0.7, 1.4, 1.5, 1.3, 1.8, 1.5, 1.2, 1.4, 1.0, 1.4, 0.6, 1.1, 1.0, 0.8, 0.9, 1.5, 1.4, 1.3, 1.8, 1.1, 0.7, 1.4, 1.6 }
        elseif kind == "vent" then { 0.75, 0.28, 1.2, 1.3, 1.7, 1.5, 1.7, 1.4, 1.0, 1.1, 1.2, 0.9, 1.1, 1.3, 2.7, 1.2, 1.8, 1.3, 1.1, 1.0, 1.2, 1.5, 1.0, 0.7, 0.4, 1.6, 1.0, 1.8, 1.5, 1.8, 1.7, 1.3, 0.9, 0.8, 0.4, 1.3, 1.2 }
        else { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 }
    multipliers[38] = 1.0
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
        strengths[30] += randf(0.5, 6) * multipliers[30]
        strengths[31] += randf(0.5, 5) * multipliers[31]
        strengths[32] += randf(0.5, 4) * multipliers[32]
        strengths[33] += randf(1, 8) * multipliers[33]
        strengths[34] += randf(0.2, 3) * multipliers[34]
        strengths[35] += randf(0.05, 1) * multipliers[35]
        strengths[36] += randf(0.5, 5) * multipliers[36]
        strengths[37] += randf(0.5, 5) * multipliers[37]
        strengths[38] += randf(0.05, 0.35)
        spots[#spots + 1] = { x = x, y = y, radius = randf(170, 460), strengths = strengths }
    end
    env.spots = spots
    for f, definition in FIELDS do
        local field_multiplier = multipliers[f] or 1.0
        local values = table.create(FIELD_COUNT, definition.base * field_multiplier)
        local next_values = table.create(FIELD_COUNT, 0)
        local source_values = table.create(FIELD_COUNT, 0)
        for gy = 0, ROWS - 1 do
            for gx = 0, COLS - 1 do
                local idx = gy * COLS + gx + 1
                local wx, wy = (gx + 0.5) * TILE, (gy + 0.5) * TILE
                local value = definition.base * field_multiplier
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
    scheduler:cancel()
    queued_simulation_dt = 0
    cell_grid:clear()
    dna_grid:clear()
    microscope_mode = false
    microscope_zoom = 1.0
    microscope_pan_x, microscope_pan_y = 0, 0
    local environment_kind = if kind == "predator" then "rich" else kind
    world = generate_environment(environment_kind)
    last_mutation_text = "Founder initialized"
    selected = nil
    selected_tab = "CELL"
    inspect_scroll = 0
    species_page = 0
    overlay_field = 0
    field_page = 0
    tool = "SELECT"
    paused = false
    speed_index = 2
    camera_x, camera_y, camera_zoom = WORLD_W * 0.5, WORLD_H * 0.5, 0.31
    if starter_count > 0 then
        for i = 1, starter_count do
            local spread_x = if kind == "predator" then 190 else 520
            local spread_y = if kind == "predator" then 160 else 420
            local x = WORLD_W * 0.5 + randf(-spread_x, spread_x)
            local y = WORLD_H * 0.5 + randf(-spread_y, spread_y)
            local starter_genes = if kind == "predator" and i == 1 then make_predatory_genome() else nil
            local cell = add_cell(x, y, 0, starter_genes, 0, randf(0.9, 1.25))
            if cell and i == 1 then selected = cell end
        end
    end
    state = "sim"
    notify(if starter_count == 0 then "Primordial environment initialized. Seed a cell to begin." else "Founder genome translated. Asexual lineage is live.")
end

local function local_chemistry(cell, idx)
    -- Reuse a per-cell scratch vector instead of allocating a fresh 37-item
    -- chemistry table on every metabolism tick.
    local values = cell.chemistry
    if not values then
        values = table.create(#FIELDS, 0)
        cell.chemistry = values
    end
    idx = idx or field_index(cell.x, cell.y)
    for f = 1, #FIELDS do values[f] = world.fields[f][idx] end
    return values
end

local function michaelis_menten(substrate, km)
    if substrate <= 0 then return 0 end
    return substrate / (km + substrate)
end

-- A compact intracellular reaction graph. Each edge is enabled by an expressed,
-- sequence-inferred protein family; concentrations and cofactor-like pools change
-- over time. Stoichiometry and yields are normalized teaching-model quantities.
local function reaction_network_step(cell, dt)
    return ReactionEngine.step(cell, dt, REACTION_NETWORK, clamp, michaelis_menten)
end

local function secrete_metabolite(cell, idx, field_index_value, pool_name, dt, rate)
    local pools = cell.metabolites
    local stored = pools[pool_name] or 0
    if stored <= 0 then return end
    local amount = math.min(stored, stored * clamp(dt * rate, 0, 0.45))
    if amount > 0 then
        world.fields[field_index_value][idx] = clamp(world.fields[field_index_value][idx] + amount * 1.8, 0, 100)
        pools[pool_name] = stored - amount
    end
end

local function enzyme_uptake(cell, trait, substrate, dt, vmax, km, passive_leak)
    if substrate <= 0 then return 0 end
    local amount = cell.traits[trait] or 0
    local kinetics = cell.kinetics and cell.kinetics[trait]
    local km_factor = kinetics and kinetics.km_factor or 1.0
    local turnover = kinetics and kinetics.turnover or 0.45
    local enzyme_term = (amount * turnover) / (0.18 + amount * turnover)
    local pH_optimum = kinetics and kinetics.ph_optimum or 7.2
    local pH_factor = math.exp(-((cell.pH - pH_optimum) / 1.65) ^ 2)
    local thermal_factor = math.exp(-((cell.temperature - 30) / 30) ^ 2)
    local damage_factor = clamp(1 - (cell.protein_damage or 0) * 0.75, 0.12, 1)
    local rate = passive_leak + vmax * enzyme_term
    local family_km = kinetics and kinetics.km or km
    local flux = dt * rate * michaelis_menten(substrate, math.max(0.05, family_km * km_factor))
        * pH_factor * thermal_factor * damage_factor
    return math.min(substrate, math.max(0, flux))
end

local function gene_expression(cell, chem, dt)
    local energy_signal = clamp(cell.energy / 90, 0, 1)
    local transcription_capacity = clamp((cell.traits.transcription or 0) + 0.12, 0.08, 2.8)
    local translation_capacity = clamp((cell.traits.translation or 0) + 0.08, 0.05, 2.8)
    local network_signals = RegulatoryNetwork.update(cell, chem, dt)
    Translation.begin_step(cell, dt)
    for gene_index, gene in cell.genes do
        local sensor_value = (chem[gene.sensor] or 0) / 100
        local threshold = math.max(0.015, gene.sensor_threshold or 0.3)
        local hill = clamp(gene.sensor_hill or 1.8, 1, 4)
        local signal = sensor_value ^ hill
        local gate = signal / (threshold ^ hill + signal + 0.00001)
        if gene.sensor_represses then gate = 1 - gate end
        local regulatory = (0.42 + gate * (gene.operator_strength or 1)) * (network_signals[gene_index] or 1)
        local stress_modifier = 1 + clamp(cell.ros * 0.12 + cell.protein_damage * 0.08, 0, 0.35)
        local energy_modifier = 0.22 + energy_signal * 0.78
        local target = clamp(gene.promoter * regulatory * stress_modifier * energy_modifier, 0.008, 1.9)
        gene.expression += (target - gene.expression) * clamp(dt * 0.9, 0, 0.35)

        local transcription = gene.expression * transcription_capacity
        gene.mrna = clamp((gene.mrna or 0) + dt * (0.12 * transcription - 0.34 * (gene.mrna or 0)), 0, 2.5)
        local translation_base = (gene.mrna or 0) * translation_capacity * cell.ribosome_capacity * energy_signal
        local translation = Translation.elongate(cell, gene, translation_base, dt)
        gene.protein_amount = clamp((gene.protein_amount or 0) + dt * (0.075 * translation - 0.022 * (gene.protein_amount or 0)), 0.02, 3.0)
    end
    cell.proteome_clock = (cell.proteome_clock or 0) - dt
    if cell.proteome_clock <= 0 then
        build_proteome(cell)
        cell.proteome_clock = 0.50
    end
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
        cell.generation + 1, child_genes, inherited, child_biomass, cell.species_id
    )
    if child then
        Organelles.partition(cell, child)
        Translation.partition(cell, child)
        MembranePhysiology.partition(cell, child)
        CellCycle.reset(cell)
        child.energy = cell.energy * 0.47
        cell.energy *= 0.53
        child.adp = cell.adp * 0.48; cell.adp *= 0.52
        child.nadh = cell.nadh; child.nadplus = cell.nadplus
        child.nadph = cell.nadph * 0.48; cell.nadph *= 0.52
        child.nadp = cell.nadp * 0.48; cell.nadp *= 0.52
        child.fad = cell.fad * 0.48; cell.fad *= 0.52
        child.fadh2 = cell.fadh2 * 0.48; cell.fadh2 *= 0.52
        child.coa = cell.coa * 0.48; cell.coa *= 0.52
        child.gtp = cell.gtp * 0.48; cell.gtp *= 0.52
        child.glutathione = cell.glutathione * 0.48; cell.glutathione *= 0.52
        child.oxidized_glutathione = cell.oxidized_glutathione * 0.48; cell.oxidized_glutathione *= 0.52
        child.nucleotide_pool = cell.nucleotide_pool * 0.48; cell.nucleotide_pool *= 0.52
        child.proton_gradient = cell.proton_gradient
        for key, value in cell.metabolites do
            child.metabolites[key] = value * 0.48
            cell.metabolites[key] = value * 0.52
        end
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

local function remove_dna_fragment(fragment)
    local index = fragment.pool_index
    if not index then return end
    dna_grid:remove(fragment)
    local last_index = #world.dna_pool
    local last = world.dna_pool[last_index]
    world.dna_pool[index] = last
    world.dna_pool[last_index] = nil
    if last and last ~= fragment then last.pool_index = index end
    fragment.pool_index = nil
end

local function release_extracellular_dna(cell)
    local idx = field_index(cell.x, cell.y)
    world.fields[27][idx] = clamp(world.fields[27][idx] + 1.8 + #cell.genes * 0.035, 0, 100)
    for _, gene in cell.genes do
        if #world.dna_pool >= 420 then break end
        local fragment = {
            x = clamp(cell.x + randf(-24, 24), 0, WORLD_W),
            y = clamp(cell.y + randf(-24, 24), 0, WORLD_H),
            gene = clone_genes({ gene })[1], age = 0,
        }
        world.dna_pool[#world.dna_pool + 1] = fragment
        fragment.pool_index = #world.dna_pool
        dna_grid:insert(fragment)
    end
end

local function has_function(cell, trait)
    for _, gene in cell.genes do
        if (gene.protein.function_scores[trait] or 0) > 0.48 then return true end
    end
    return false
end

local function dominant_function(gene)
    local best_trait, best_score = nil, 0
    for _, family in FUNCTION_FAMILIES do
        local score = gene.protein.function_scores[family.trait] or 0
        if score > best_score then
            best_trait, best_score = family.trait, score
        end
    end
    return best_trait, best_score
end

local function gene_is_core(gene)
    for trait in CORE_TRAITS do
        if (gene.protein.function_scores[trait] or 0) > 0.42 then return true end
    end
    return false
end

local function acquire_gene(cell, source_gene)
    if #cell.genes >= 40 then return false end
    local inferred_trait = dominant_function(source_gene)
    if inferred_trait and has_function(cell, inferred_trait) then return false end
    local acquired = clone_genes({ source_gene })[1]
    acquired.is_plasmid = true
    acquired.promoter = clamp(acquired.promoter * randf(0.78, 1.18), 0.12, 1.8)
    cell.genes[#cell.genes + 1] = acquired
    cell.dna = genome_dna(cell.genes)
    cell.genome_revision = (cell.genome_revision or 0) + 1
    cell.plasmid_count += 1
    build_proteome(cell)
    RegulatoryNetwork.compile(cell)
    cell.proteome_clock = 0.50
    cell.molecular = nil
    cell.membrane_state = nil
    Membrane.ensure(cell)
    if world.species_manager then
        local previous_species = cell.species_id
        local record, newly_formed = world.species_manager:reclassify(cell)
        if record then
            cell.color = gfx.hsv((record.id * 0.137) % 1, 0.58, 0.95)
            if newly_formed then
                record.parent_species_id = previous_species
                world.total_speciation_events = (world.total_speciation_events or 0) + 1
            end
        end
    end
    return true
end

local function ecology_step(dt)
    -- Environmental DNA fragments can be acquired by naturally competent cells.
    for cell_index, cell in world.cells do
        if (cell.traits.competence or 0) > 0.16 and #world.dna_pool > 0 and math.random() < dt * 0.012 * cell.traits.competence then
            dna_grid:query_radius_into(cell.x, cell.y, 190, dna_candidates)
            local best, best_d2 = nil, 190 * 190
            for _, fragment in dna_candidates do
                local d2 = distance2(cell.x, cell.y, fragment.x, fragment.y)
                if d2 < best_d2 then best, best_d2 = fragment, d2 end
            end
            if best and acquire_gene(cell, best.gene) then
                remove_dna_fragment(best)
                local idx = field_index(cell.x, cell.y)
                world.fields[27][idx] = math.max(0, world.fields[27][idx] - 0.5)
                world.mutations_total += 1
                last_mutation_text = string.format("Cell %d acquired %s by transformation", cell.id, best.gene.name)
            end
        end
        if cell_index % 64 == 0 then coroutine.yield() end
    end

    -- Reuse the persistent spatial hash for contact-limited transfer. This avoids
    -- rebuilding string-keyed buckets every ecology tick.
    for donor_index, donor in world.cells do
        if (donor.traits.conjugation or 0) > 0.20 and math.random() < dt * 0.018 * donor.traits.conjugation then
            cell_grid:query_radius_into(donor.x, donor.y, 62, neighbor_candidates)
            table.clear(transfer_candidates)
            for _, other in neighbor_candidates do
                if other ~= donor and (other.traits.competence or 0) > 0.10
                    and distance2(donor.x, donor.y, other.x, other.y) < 62 * 62 then
                    transfer_candidates[#transfer_candidates + 1] = other
                end
            end
            if #transfer_candidates > 0 then
                local recipient = transfer_candidates[math.random(1, #transfer_candidates)]
                table.clear(transferable_genes)
                local transferable = transferable_genes
                for _, gene in donor.genes do
                    local inferred_trait = dominant_function(gene)
                    if gene.is_plasmid or not gene_is_core(gene) then
                        if not inferred_trait or not has_function(recipient, inferred_trait) then
                            transferable[#transferable + 1] = gene
                        end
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
        if donor_index % 64 == 0 then coroutine.yield() end
    end

    -- Extracellular DNA decays; fragments that persist too long are removed.
    for i = #world.dna_pool, 1, -1 do
        local fragment = world.dna_pool[i]
        fragment.age += dt
        if fragment.age > 520 then remove_dna_fragment(fragment) end
        if i % 64 == 0 then coroutine.yield() end
    end
end

local function metabolism_step(dt)
    if not world then return end
    for i = #world.cells, 1, -1 do
        local cell = world.cells[i]
        if cell.consumed then
            if selected == cell then selected = nil end
            cell_grid:remove(cell)
            if world.species_manager then world.species_manager:unregister(cell) end
            table.remove(world.cells, i)
        else
        cell.age += dt
        local idx = field_index(cell.x, cell.y)
        local chem = local_chemistry(cell, idx)
        gene_expression(cell, chem, dt)
        local tr = cell.traits
        Predation.digest(cell, dt)
        Biofilm.update(cell, world, idx, dt)

        -- Passive gas diffusion plus transporter-limited uptake. Missing transport
        -- loci produce only a tiny leak instead of granting every cell every nutrient.
        local glucose = field_take_at(idx, 1,
            enzyme_uptake(cell, "glucose", chem[1], dt, 1.75, 5, 0.012))
        local oxygen_capacity = clamp(tr.oxygen * 0.55 + tr.respiration * 0.45, 0, 1.4)
        local oxygen_need = glucose * (0.65 + tr.respiration * 0.35)
        local oxygen = field_take_at(idx, 2,
            math.min(oxygen_need, dt * (0.015 + oxygen_capacity * 0.90) * michaelis_menten(chem[2], 4)))
        local nitrate = field_take_at(idx, 3,
            enzyme_uptake(cell, "nitrogen", chem[3], dt, 0.20, 7, 0.0015))
        local nitrate_resp = field_take_at(idx, 3,
            dt * tr.nitrate_respiration * 0.12 * michaelis_menten(chem[3], 7))
        local ammonium = field_take_at(idx, 7,
            enzyme_uptake(cell, "nitrogen", chem[7], dt, 0.22, 5, 0.002))
        local phosphate = field_take_at(idx, 4,
            enzyme_uptake(cell, "phosphate", chem[4], dt, 0.16, 4, 0.0015))
        local sulfate = field_take_at(idx, 5,
            enzyme_uptake(cell, "sulfur", chem[5], dt, 0.10, 5, 0.001))
        local sulfate_resp = field_take_at(idx, 5,
            dt * tr.sulfate_respiration * 0.08 * michaelis_menten(chem[5], 5))
        local iron_multiplier = 1 + clamp(tr.siderophore * 0.55, 0, 1.2) * michaelis_menten(chem[26], 1)
        local iron = field_take_at(idx, 6,
            enzyme_uptake(cell, "iron", chem[6], dt, 0.075, 3, 0.0007) * iron_multiplier)
        local water = field_take_at(idx, 9, dt * 0.09 * michaelis_menten(chem[9], 4))
        local potassium = field_take_at(idx, 10,
            enzyme_uptake(cell, "potassium", chem[10], dt, 0.12 + tr.osmoregulation * 0.025, 6, 0.002))
        local magnesium = field_take_at(idx, 11,
            enzyme_uptake(cell, "magnesium", chem[11], dt, 0.10, 5, 0.0015))
        local calcium = field_take_at(idx, 12,
            enzyme_uptake(cell, "calcium", chem[12], dt, 0.07, 4, 0.001))
        local zinc = field_take_at(idx, 13,
            enzyme_uptake(cell, "zinc", chem[13], dt, 0.035, 2, 0.0003))
        local bicarbonate = field_take_at(idx, 14,
            enzyme_uptake(cell, "bicarbonate", chem[14], dt, 0.10, 8, 0.001))
        local sulfide = field_take_at(idx, 15,
            enzyme_uptake(cell, "sulfide_oxidation", chem[15], dt, 0.12, 3, 0.0005))
        local amino_acids = field_take_at(idx, 19,
            dt * (0.003 + tr.translation * 0.05) * michaelis_menten(chem[19], 4))
        local fatty_acids = field_take_at(idx, 20,
            dt * (0.002 + tr.membrane * 0.045) * michaelis_menten(chem[20], 3))
        local nitrite = field_take_at(idx, 21,
            dt * (0.002 + tr.nitrogen * 0.045) * michaelis_menten(chem[21], 4))
        local urea = field_take_at(idx, 22,
            dt * (0.002 + tr.nitrogen * 0.03) * michaelis_menten(chem[22], 4))
        local acetate = field_take_at(idx, 17, dt * (0.003 + tr.glycolysis * 0.035) * michaelis_menten(chem[17], 4))
        local pyruvate = field_take_at(idx, 18, dt * (0.003 + tr.glycolysis * 0.03) * michaelis_menten(chem[18], 4))
        local hydrogen = field_take_at(idx, 28,
            enzyme_uptake(cell, "hydrogen_oxidation", chem[28], dt, 0.18, 3, 0.0005))
        local methane = field_take_at(idx, 29,
            enzyme_uptake(cell, "methane_oxidation", chem[29], dt, 0.12, 4, 0.0003))
        local lactate = field_take_at(idx, 16, dt * (0.002 + tr.lactate_fermentation * 0.025) * michaelis_menten(chem[16], 4))
        local formate = field_take_at(idx, 30, enzyme_uptake(cell, "formate_oxidation", chem[30], dt, 0.12, 2.5, 0.0004))
        local succinate = field_take_at(idx, 31, enzyme_uptake(cell, "succinate_oxidation", chem[31], dt, 0.10, 3, 0.0003))
        local malate = field_take_at(idx, 32, enzyme_uptake(cell, "malate_oxidation", chem[32], dt, 0.08, 3, 0.0002))
        local glycerol = field_take_at(idx, 33, enzyme_uptake(cell, "glycerol_use", chem[33], dt, 0.15, 4, 0.0004))
        local ethanol = field_take_at(idx, 34, enzyme_uptake(cell, "ethanol_oxidation", chem[34], dt, 0.11, 3, 0.0003))
        local acetaldehyde = field_take_at(idx, 35, enzyme_uptake(cell, "aldehyde_oxidation", chem[35], dt, 0.08, 2, 0.0002))
        local ribose = field_take_at(idx, 36, enzyme_uptake(cell, "ribose_use", chem[36], dt, 0.10, 3, 0.0003))
        local glutamate = field_take_at(idx, 37, enzyme_uptake(cell, "amino_acid_catabolism", chem[37], dt, 0.08, 3, 0.0002))

        local pools = cell.metabolites
        pools.pyruvate = clamp(pools.pyruvate + pyruvate, 0, 14)
        pools.lactate = clamp(pools.lactate + lactate, 0, 14)
        pools.acetate = clamp(pools.acetate + acetate, 0, 14)
        pools.formate = clamp(pools.formate + formate, 0, 14)
        pools.succinate = clamp(pools.succinate + succinate, 0, 14)
        pools.malate = clamp(pools.malate + malate, 0, 14)
        pools.glycerol = clamp(pools.glycerol + glycerol, 0, 14)
        pools.ethanol = clamp(pools.ethanol + ethanol, 0, 14)
        pools.acetaldehyde = clamp(pools.acetaldehyde + acetaldehyde, 0, 14)
        pools.ribose = clamp(pools.ribose + ribose, 0, 14)
        pools.glutamate = clamp(pools.glutamate + glutamate, 0, 14)
        pools.urea = clamp(pools.urea + urea, 0, 14)
        pools.glucose6P = clamp(pools.glucose6P + glucose * 0.16, 0, 14)
        local reaction_atp, reaction_nadh, reaction_fadh2, reaction_gtp = reaction_network_step(cell, dt)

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
        local mitochondrial_atp, mitochondrial_share = Organelles.update(cell, dt, oxygen, aerobic_fraction)
        local electron_donor_flux = hydrogen * tr.hydrogen_oxidation + sulfide * tr.sulfide_oxidation
            + methane * tr.methane_oxidation * 0.65
        local nadh_produced = glycolytic_flux * 0.42 + electron_donor_flux * 0.28 + reaction_nadh
        local nadh_oxidized = glycolytic_flux * (aerobic_fraction + nitrate_fraction * 0.58 + sulfate_fraction * 0.32)
        cell.nadh = clamp(cell.nadh + nadh_produced - nadh_oxidized, 0, 2.0)
        cell.nadplus = clamp(2.0 - cell.nadh, 0, 2.0)
        -- NADPH/glutathione represent a separate biosynthetic antioxidant redox pool.
        local nadph_regen = dt * (0.008 * tr.glycolysis + 0.005 * tr.tca_cycle + 0.004 * tr.amino_acid_catabolism + 0.022 * tr.pentose_phosphate)
        local detox_demand = math.min(cell.oxidized_glutathione, cell.ros * dt * (0.012 + tr.antioxidant * 0.025))
        local detox_flux = math.min(detox_demand, cell.nadph * 0.08)
        cell.nadph = clamp(cell.nadph + nadph_regen - detox_flux * 0.7, 0, 2.5)
        cell.nadp = clamp(2.0 - cell.nadph, 0, 2.0)
        cell.glutathione = clamp(cell.glutathione + detox_flux * 0.85 - cell.ros * dt * 0.001, 0, 2.0)
        cell.oxidized_glutathione = clamp(cell.oxidized_glutathione + cell.ros * dt * 0.001 - detox_flux, 0, 2.0)

        -- Flavin cofactors shuttle electrons from succinate oxidation into the
        -- respiratory chain. Nucleotide precursors are budgeted separately from
        -- generic carbon stores so replication has a real material constraint.
        local fad_reoxidation = math.min(cell.fadh2, dt * (0.040 * aerobic_fraction
            + 0.018 * nitrate_fraction + 0.008 * sulfate_fraction) * tr.respiration)
        cell.fadh2 = clamp(cell.fadh2 + reaction_fadh2 - fad_reoxidation, 0, 1.5)
        cell.fad = clamp(cell.fad + fad_reoxidation, 0, 1.5)
        local nucleotide_synthesis = dt * (0.014 * tr.pentose_phosphate
            + 0.0025 * tr.glycolysis + 0.0015 * tr.amino_acid_catabolism)
        local nucleotide_use = dt * (0.0018 * tr.transcription + 0.0024 * tr.translation)
        cell.nucleotide_pool = clamp(cell.nucleotide_pool + nucleotide_synthesis - nucleotide_use, 0, 2.2)
        cell.gtp = clamp(cell.gtp + reaction_gtp, 0, 1.5)
        local redox_capacity = clamp(cell.nadplus / 0.9, 0.08, 1.0)
        local atp_from_glycolysis = glycolytic_flux * (0.55 + fermentation_fraction * 0.25)
        local atp_from_respiration = glycolytic_flux * (2.0 * aerobic_fraction * (1 - mitochondrial_share * 0.30)
            + 1.05 * nitrate_fraction + 0.62 * sulfate_fraction)
        local atp_from_alt_donors = electron_donor_flux * (0.55 + aerobic_fraction * 0.9)
        local proton_pumping = aerobic_fraction * 0.13 + nitrate_fraction * 0.055 + sulfate_fraction * 0.035
        cell.proton_gradient = clamp(cell.proton_gradient + dt * (proton_pumping - tr.respiration * 0.025 - 0.012), 0.02, 1.5)
        local atp_synthase_flux = math.min(cell.proton_gradient, cell.adp / 50) * tr.respiration * 0.34
        local atp_yield = (atp_from_glycolysis + atp_from_respiration + atp_from_alt_donors) * redox_capacity
            + atp_synthase_flux * dt * 2.2 + reaction_atp + fad_reoxidation * 1.25 + mitochondrial_atp

        -- Assimilation and storage. Carbon and nitrogen can be assimilated into
        -- amino-acid precursors; fatty-acid synthesis consumes carbon and ATP.
        local n_assimilated = nitrate * 0.70 + ammonium * 0.90 + nitrite * 0.35
        cell.stores.C += glucose * 0.34 + acetate * 0.18 + pyruvate * 0.14 + methane * tr.methane_oxidation * 0.12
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
        secrete_metabolite(cell, idx, 16, "lactate", dt, 0.045)
        secrete_metabolite(cell, idx, 17, "acetate", dt, 0.035)
        secrete_metabolite(cell, idx, 18, "pyruvate", dt, 0.030)
        secrete_metabolite(cell, idx, 8, "CO2", dt, 0.040)
        secrete_metabolite(cell, idx, 30, "formate", dt, 0.025)
        secrete_metabolite(cell, idx, 31, "succinate", dt, 0.025)
        secrete_metabolite(cell, idx, 32, "malate", dt, 0.025)
        secrete_metabolite(cell, idx, 34, "ethanol", dt, 0.020)

        local translation_cost = dt * (0.035 + tr.translation * 0.055) * cell.ribosome_capacity
        local maintenance = dt * (0.22 + cell.biomass * 0.11 + cell.protein_damage * 0.12)
        local atp_used = maintenance + translation_cost
        local gtp_used = math.min(cell.gtp, translation_cost * 0.12)
        cell.gtp = math.max(0, cell.gtp - gtp_used)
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
        local nucleotide_factor = math.min(clamp(cell.stores.P / 0.12, 0, 1), clamp(cell.stores.N / 0.25, 0, 1),
            clamp(cell.stores.C / 0.4, 0, 1), clamp(cell.nucleotide_pool / 0.18, 0, 1))
        local cycle_gate = CellCycle.update(cell, dt, nutrient_factor, energy_factor, cell.last_thermal_stress or 0)
        local replication_rate = tr.replication * energy_factor * nucleotide_factor * (0.012 + cell.dna_integrity * 0.018) * cycle_gate
        local replication_increment = 0
        if tr.replication > 0.08 then
            local next_progress = clamp(cell.replication_progress + dt * replication_rate, 0, 1)
            replication_increment = next_progress - cell.replication_progress
            cell.replication_progress = next_progress
            cell.stores.C = math.max(0, cell.stores.C - replication_increment * 0.12)
            cell.stores.N = math.max(0, cell.stores.N - replication_increment * 0.06)
            cell.stores.P = math.max(0, cell.stores.P - replication_increment * 0.08)
            cell.nucleotide_pool = math.max(0, cell.nucleotide_pool - replication_increment * 0.18)
            cell.energy = math.max(0, cell.energy - replication_increment * 2.4)
        end
        local septum_rate = tr.division * energy_factor * nutrient_factor * 0.050 * cycle_gate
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
        cell.last_thermal_stress = thermal_stress
        cell.osmotic_stress = math.max(0, world.salinity - 0.42 - tr.osmoregulation * 0.22) * 0.003
        local redox_protection = clamp(cell.glutathione * 0.10 + cell.nadph * 0.055, 0, 0.19)
        local oxidative_stress = ((chem[2] > 72 and 0.0028 or 0.0008) + chem[23] * 0.00005 + cell.ros * 0.001)
            * (1 - redox_protection)
        local antioxidant_protection = clamp(tr.antioxidant * 0.035, 0, 0.045)
        local bacteriocin_exposure = math.max(0, chem[25] - tr.resistance * 1.2) * 0.0008
        cell.ros = clamp(cell.ros + oxidative_stress * dt - antioxidant_protection * dt * 0.25, 0, 1.5)
        cell.protein_damage = clamp(cell.protein_damage + (cell.ros * 0.0015 + thermal_stress) * dt - tr.folding * 0.00055 * dt, 0, 1)
        cell.pH = clamp(cell.pH + (7.15 - cell.pH) * 0.008 + (fermentation_fraction * glycolytic_flux - aerobic_fraction * glycolytic_flux) * 0.006, 4.2, 9.2)
        cell.membrane_potential = clamp(cell.proton_gradient, 0.05, 1.5)
        local membrane_damage = MembranePhysiology.update(cell, dt, cell.temperature, chem[10], chem[12])
        local starvation = if cell.energy < 6 then 0.020 else 0
        local ph_stress = math.max(0, math.abs(cell.pH - 7.2) - 0.8) * 0.004
        cell.health = clamp(cell.health + 0.0008 - oxidative_stress * 0.50 - ph_stress - cell.osmotic_stress
            - thermal_stress - bacteriocin_exposure + antioxidant_protection * 0.6 - starvation
            - cell.protein_damage * 0.0008 - membrane_damage * 0.30, 0, 1)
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
        local drag = math.max(0, 1 - dt * (0.48 + (1 - motility) * 0.55 + (cell.surface_drag or 0) * 1.8))
        cell.vx *= drag; cell.vy *= drag
        local max_speed = 9 + tr.motility * 10
        local speed = math.sqrt(cell.vx * cell.vx + cell.vy * cell.vy)
        if speed > max_speed then cell.vx = cell.vx / speed * max_speed; cell.vy = cell.vy / speed * max_speed end
        if not cell.being_engulfed_by then
            cell.x = clamp(cell.x + cell.vx * dt, cell_radius(cell), WORLD_W - cell_radius(cell))
            cell.y = clamp(cell.y + cell.vy * dt, cell_radius(cell), WORLD_H - cell_radius(cell))
        else
            cell.vx, cell.vy = 0, 0
        end
        cell_grid:update(cell)
        Biofilm.apply_adhesion(cell, cell_grid, dt, neighbor_candidates)
        Membrane.update(cell, dt)
        local transferred_genes = Organelles.drain_transfers(cell)
        for _, transferred_gene in transferred_genes do
            acquire_gene(cell, transferred_gene)
        end
        Organelles.clear_transfers(cell)

        if cell.energy <= 0.1 then cell.health -= dt * 0.018 end
        if cell.health <= 0 then
            if not cell.consumed then release_extracellular_dna(cell) end
            if selected == cell then selected = nil end
            cell_grid:remove(cell)
            if world.species_manager then world.species_manager:unregister(cell) end
            table.remove(world.cells, i)
            if not cell.consumed then world.total_deaths += 1 end
        end
        end
        if i % 64 == 0 then coroutine.yield() end
    end
    Predation.update(world, cell_grid, dt, neighbor_candidates)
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
                local decay = if f == 38 then 0.0012 elseif f == 24 then 0.010 elseif f == 25 then 0.035 elseif f == 26 then 0.012 elseif f == 27 then 0.018
                    elseif f == 16 or f == 17 or f == 18 then 0.004 else 0
                target[idx] = clamp(v + lap * rate * 0.20 + source[idx] + regeneration - v * decay, 0, 100)
            end
        end
        if f % 2 == 0 then coroutine.yield() end
    end
    for f = 1, #FIELDS do
        world.fields[f], world.next_fields[f] = world.next_fields[f], world.fields[f]
    end
end

local function run_simulation_batch(dt)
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

local function simulate(dt)
    if not world or dt <= 0 then return end
    queued_simulation_dt = math.min(queued_simulation_dt + dt, 3.0)
end

local function pump_simulation_jobs()
    if not world then return end
    if not scheduler:is_busy() then
        if queued_simulation_dt <= 0 then return end
        local batch_dt = math.min(queued_simulation_dt, 1.0)
        queued_simulation_dt -= batch_dt
        scheduler:start(function()
            run_simulation_batch(batch_dt)
        end)
    end
    local population = #world.cells
    local budget = if population > 700 then 4 elseif population > 420 then 5 elseif population > 180 then 7 else 9
    local fps = time.fps()
    if fps < 24 then
        budget = math.max(2, budget - 2)
    elseif fps > 58 then
        budget = math.min(11, budget + 2)
    end
    local err = scheduler:pump(budget)
    if err then
        scheduler:cancel()
        queued_simulation_dt = 0
        notify("Simulation task error: " .. string.sub(tostring(err), 1, 72))
        log.error(tostring(err))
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
            elseif f == 24 or f == 25 or f == 26 or f == 27 or f == 38 then 0
            elseif f == 28 then 12 elseif f == 29 then 6
            elseif f >= 30 then 10 else 24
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
    local half_w, half_h = W / (2 * camera_zoom), H / (2 * camera_zoom)
    local left, right = camera_x - half_w, camera_x + half_w
    local top, bottom = camera_y - half_h, camera_y + half_h
    for _, spot in world.spots do
        local r = spot.radius * 0.28
        if overlay_field == 0 and spot.x + r >= left and spot.x - r <= right
            and spot.y + r >= top and spot.y - r <= bottom then
            gfx.ring(spot.x, spot.y, r, 1, 0x5da4bb36)
        end
    end
end

local function draw_cell(cell)
    local r = cell_radius(cell)
    local vitality = clamp(cell.health, 0.12, 1)
    local tint = cell.color
    local membrane_segments = if camera_zoom > 0.72 then 28 else if camera_zoom > 0.43 then 14 else 8
    Membrane.draw_fill(cell, cell.x, cell.y, r * 0.94, membrane_segments, tint)
    Membrane.draw_outline(cell, cell.x, cell.y, r, membrane_segments, 0x9cf4dfff, 0x65bdaeff)
    if camera_zoom < 0.43 then
        if selected == cell then gfx.ring(cell.x, cell.y, r + 5, 1.5, 0xfff4a2ff) end
        if vitality < 0.55 then gfx.ring(cell.x, cell.y, r + 2, 1, 0xf27777cc) end
        return
    end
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

local function draw_microscope_scene()
    visible_cell_count = 0
    culled_cell_count = #world.cells
    gfx.camera_reset()
    gfx.clear(0x050d17ff)
    local view_x, view_y = 180, 42
    local view_w, view_h = W - 360, H - 94
    gfx.rrect(view_x, view_y, view_w, view_h, 8, 0xe10c1a2aff)
    gfx.rrect(view_x + 4, view_y + 4, view_w - 8, view_h - 8, 6, 0xf0112638ff)
    if not selected then
        gfx.text("MICROSCOPE: NO CELL SELECTED", view_x + 24, view_y + 30, 12, 0xf2d28bff)
        gfx.text("Select a cell in WORLD mode, then open the microscope.", view_x + 24, view_y + 56, 8, 0xb4c7d9ff)
        return
    end
    local cell = selected
    -- All enlarged cell geometry is clipped to the microscope viewport. At high
    -- magnification the user can pan the specimen without drawing over the UI.
    gfx.clip(view_x + 5, view_y + 5, view_w - 10, view_h - 10)
    local cx = view_x + view_w * 0.50 + microscope_pan_x
    local cy = view_y + view_h * 0.48 + microscope_pan_y
    local base_r = math.min(view_w * 0.34, view_h * 0.35)
    local r = base_r * microscope_zoom
    local dna_w, dna_h = r * 1.02, r * 0.36
    local health_color = gfx.hsv(0.31 * clamp(cell.health, 0, 1), 0.72, 0.88)
    gfx.text("LIVE CELL CROSS-SECTION  |  " .. cell_name(cell), view_x + 16, view_y + 13, 8, 0xc9f4e8ff)
    gfx.text(string.format("MAG %.1fx  |  pH %.2f  |  ATP %.1f  |  Vm %.2f", microscope_zoom, cell.pH, cell.energy, cell.membrane_potential), view_x + 16, view_y + 27, 8, 0x91b8ceff)

    -- Prokaryotic envelope: capsule-like wall, membrane, periplasm and cytosol.
    Membrane.draw_fill(cell, cx, cy, r * 0.91, 48, 0x365c73ff)
    Membrane.draw_fill(cell, cx, cy, r * 0.875, 48, 0x22546aff)
    Membrane.draw_fill(cell, cx, cy, r * 0.84, 48, 0x1c4359ff)
    Membrane.draw_fill(cell, cx, cy, r * 0.80, 48, 0x1a354cff)
    Membrane.draw_outline(cell, cx, cy, r, 48, health_color, 0x8ccab7ff)

    Molecular.draw_inside(cell, cx, cy, r)
    Organelles.draw(cell, cx, cy, r)

    -- Labels and leader lines.
    local lx = view_x + 14
    gfx.text("CELL WALL", lx, view_y + 62, 8, 0xaed3c8ff)
    gfx.line(lx + 58, view_y + 67, cx - r * 0.86, cy - r * 0.46, 1, 0x9cc9c0dd)
    gfx.text("CYTOPLASMIC MEMBRANE", lx, view_y + 77, 8, 0x8ee5cfff)
    gfx.line(lx + 112, view_y + 82, cx - r * 0.90, cy - r * 0.12, 1, 0x8ee5cfdd)
    local rx = view_x + view_w - 155
    gfx.text("NUCLEOID / DNA", rx, view_y + 62, 8, 0x9ce8ddff)
    gfx.line(rx, view_y + 68, cx + dna_w * 0.42, cy - r * 0.12, 1, 0x9ce8dddd)
    gfx.text("RIBOSOMES", rx, view_y + 80, 8, 0xf0d49aff)
    gfx.line(rx, view_y + 86, cx + r * 0.43, cy + r * 0.31, 1, 0xf0d49add)
    gfx.text("PROTEIN COMPLEXES", rx, view_y + 98, 8, 0xcaa9ffff)
    gfx.line(rx, view_y + 104, cx + r * 0.25, cy - r * 0.48, 1, 0xcaa9ffdd)

    local footer_y = view_y + view_h - 35
    local symbiont_count = cell.organelles and #cell.organelles.symbionts or 0
    local mito_units = cell.organelles and cell.organelles.mitochondrial_units or 0
    gfx.text(string.format("%d GENES | %d PROTEINS | %d SYMB | %.1f MITO UNITS", #cell.genes, #cell.proteins, symbiont_count, mito_units), view_x + 16, footer_y, 8, 0xc1d8e8ff)
    gfx.text("Flexible membrane + phagocytic vesicles are schematic; drag to pan, scroll/pinch to 24x.", view_x + 16, footer_y + 13, 8, 0x7898adff)
    gfx.clip()
end

local function draw_world_scene()
    draw_background()
    draw_environment()
    draw_sources()
    local half_w, half_h = W / (2 * camera_zoom), H / (2 * camera_zoom)
    local left, right = camera_x - half_w, camera_x + half_w
    local top, bottom = camera_y - half_h, camera_y + half_h
    visible_cell_count = 0
    cell_grid:query_aabb_into(left - 30, top - 30, right + 30, bottom + 30, draw_candidates)
    for _, cell in draw_candidates do
        local radius = cell_radius(cell)
        if cell.x + radius >= left and cell.x - radius <= right
            and cell.y + radius >= top and cell.y - radius <= bottom then
            draw_cell(cell)
            visible_cell_count += 1
        end
    end
    culled_cell_count = math.max(0, #world.cells - visible_cell_count)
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
    local species_count = world.species_manager and world.species_manager.active_count or 0
    local header_stats = string.format("%d CELLS | %d SPECIES | %d EATEN | %d DIV | %s | %d FPS", count, species_count, world.total_predations or 0, world.total_divisions, format_time(world.time), time.fps())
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
    button(x + 8, y + h - 80, 148, 22, microscope_mode and "RETURN TO WORLD" or "OPEN MICROSCOPE", "microscope", nil, microscope_mode)
    button(x + 8, y + h - 51, 70, 22, "WIPE CELLS", "clear_cells")
    button(x + 84, y + h - 51, 72, 22, "NEW WORLD", "menu")
    gfx.text("Drag/pinch pan | wheel zoom | M microscope", x + 10, y + h - 19, 8, 0x7089a0ff)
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
    local species = world.species_manager and world.species_manager:get(selected.species_id)
    gfx.text("GEN " .. selected.generation .. "   AGE " .. string.format("%.0fs", selected.age), x + 10, y + 23, 8, 0x91a8beff)
    gfx.text("SPECIES: " .. (species and species.name or "Unassigned"), x + 10, y + 36, 8, 0x9de2ceff)
    draw_bar(x + 10, y + 54, w - 20, selected.health * 100, 100, 0x67d9a9ff, "MEMBRANE INTEGRITY")
    draw_bar(x + 10, y + 83, w - 20, selected.energy, 130, 0xffd477ff, "ATP / ENERGY RESERVE")
    draw_bar(x + 10, y + 112, w - 20, selected.biomass, 1.92, 0x76c9ffff, "BIOMASS / DIVISION 1.92")
    gfx.text("INTRACELLULAR STORES", x + 10, y + 145, 8, 0x91b1c9ff)
    local store_rows = {
        { "CARBON", selected.stores.C, 4, 0xffb34aff },
        { "NITROGEN", selected.stores.N, 2, 0x77e6a1ff },
        { "PHOSPHATE", selected.stores.P, 1, 0xbaa2ffff },
        { "SULFUR", selected.stores.S, 0.8, 0xffdc72ff },
        { "IRON", selected.stores.Fe, 0.5, 0xff8b76ff },
    }
    for i, row in store_rows do
        local yy = y + 161 + (i - 1) * 27
        draw_bar(x + 10, yy, w - 20, row[2], row[3], row[4], row[1] .. "  " .. string.format("%.2f", row[2]))
    end
    gfx.text(string.format("K %.2f | Mg %.2f | Ca %.2f | Zn %.3f", selected.stores.K, selected.stores.Mg, selected.stores.Ca, selected.stores.Zn), x + 10, y + 287, 8, 0xbdd2e4ff)
    gfx.text(string.format("pH %.2f | Vm %.2f | ROS %.2f", selected.pH, selected.membrane_potential, selected.ros), x + 10, y + 304, 8, 0xbdd2e4ff)
    gfx.text("GENOME: " .. #selected.dna .. " bp / " .. #selected.genes .. " genes", x + 10, y + 322, 8, 0xbdd2e4ff)
    gfx.text("PROTEINS: " .. #selected.proteins .. " translated", x + 10, y + 337, 8, 0xbdd2e4ff)
    gfx.text("DIVISIONS: " .. selected.division_count .. "  MUTATIONS: " .. selected.mutation_count, x + 10, y + 352, 8, 0xbdd2e4ff)
    gfx.text(string.format("ATP %.1f | ADP %.1f | NADH %.2f", selected.energy, selected.adp, selected.nadh), x + 10, y + 365, 8, 0xbdd2e4ff)
    gfx.text(string.format("NADPH %.2f | FADH2 %.2f | CoA %.2f", selected.nadph, selected.fadh2, selected.coa), x + 10, y + 379, 8, 0xbdd2e4ff)
    gfx.text(string.format("DNA %.0f%% | SEP %.0f%% | %.1fC", selected.replication_progress * 100, selected.septum_progress * 100, selected.temperature), x + 10, y + 393, 8, 0xe2c98fff)
    gfx.text("TRAIT SCORES", x + 10, y + 407, 8, 0x91b1c9ff)
    gfx.text(string.format("Transport %.2f | Resp. %.2f", selected.traits.transport, selected.traits.respiration), x + 10, y + 421, 8, 0xd2e0ecff)
    gfx.text(string.format("Repair %.2f | Motility %.2f", selected.traits.repair, selected.traits.motility), x + 10, y + 434, 8, 0xd2e0ecff)
    gfx.text("CYCLE: " .. (selected.cell_cycle and selected.cell_cycle.phase or "G1") .. " | SYMB: " .. tostring(selected.organelles and #selected.organelles.symbionts or 0), x + 10, y + 448, 7, 0x9bdcc8ff)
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
        gfx.text(string.format("%02d  %s", i, string.sub(p.predicted_function, 1, 24)), x + 13, yy + 6, 8, 0xe0eeeaff)
        gfx.text(string.format("%d aa | %.2f kDa | pI %.1f", p.length, p.estimated_mass_kda, p.pi), x + 13, yy + 20, 8, 0xaec3d5ff)
        gfx.text(string.format("confidence %.2f | cat %.2f | amt %.2f", p.function_confidence, p.catalytic, gene.protein_amount), x + 13, yy + 34, 8, 0x82d9c5ff)
        gfx.text(string.format("mRNA %.2f | pocket H%.2f C%+.2f", gene.mrna, p.binding_pocket.hydrophobicity, p.binding_pocket.charge), x + 13, yy + 43, 8, 0xb7c9d9ff)
    end
    button(x + 10, y + 405, 62, 22, "PREV", "protein_scroll", -1)
    button(x + 80, y + 405, 62, 22, "NEXT", "protein_scroll", 1)
end

local function draw_reaction_tab(x, y, w)
    if not selected then
        gfx.text("SEED OR SELECT A CELL", x + 10, y + 10, 8, 0xf2d28bff)
        return
    end
    gfx.text("INTRACELLULAR REACTION FLUX", x + 10, y + 8, 8, 0xb9e9dcff)
    local active_edges = 0
    for _, reaction in REACTION_NETWORK do
        if (selected.last_reactions[reaction.name] or 0) > 0.00001 then active_edges += 1 end
    end
    gfx.text(string.format("Active edges: %d / %d", active_edges, #REACTION_NETWORK), x + 10, y + 23, 8, 0x9db1c3ff)
    local shown = 0
    for _, reaction in REACTION_NETWORK do
        local flux = selected.last_reactions[reaction.name] or 0
        if flux > 0.000001 and shown < 9 then
            local yy = y + 48 + shown * 29
            gfx.text(string.sub(reaction.name, 1, 22), x + 10, yy, 8, 0xdceaefff)
            gfx.text(string.format("%s -> %s   %.4f", reaction.substrate, reaction.product, flux), x + 10, yy + 12, 8, 0x8fcfbeff)
            shown += 1
        end
    end
    if shown == 0 then
        gfx.text("No measurable enzyme flux yet.", x + 10, y + 56, 8, 0xf0d29aff)
        gfx.text("This cell may lack the required gene", x + 10, y + 72, 8, 0x9db1c3ff)
        gfx.text("or currently lack its substrate.", x + 10, y + 85, 8, 0x9db1c3ff)
    end
    gfx.text(string.format("TOTAL FLUX %.5f", selected.reaction_total or 0), x + 10, y + 310, 8, 0xf0d49aff)
    local pool_y = y + 328
    gfx.text(string.format("Pyr %.2f  AcCoA %.2f  Succ %.2f", selected.metabolites.pyruvate, selected.metabolites.acetylCoA, selected.metabolites.succinate), x + 10, pool_y, 8, 0xa8c8d8ff)
    gfx.text(string.format("Citrate %.3f  OAA %.3f  NADPH %.2f", selected.metabolites.citrate, selected.metabolites.oxaloacetate, selected.nadph), x + 10, pool_y + 14, 8, 0x8fcfbeff)
    gfx.text(string.format("Nucleotide pool %.2f  GTP %.2f  FADH2 %.2f", selected.nucleotide_pool, selected.gtp, selected.fadh2), x + 10, pool_y + 28, 8, 0x8fcfbeff)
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

local function draw_species_tab(x, y, w)
    local manager = world.species_manager
    if not manager then
        gfx.text("SPECIES REGISTRY UNAVAILABLE", x + 10, y + 12, 8, 0xf2d28bff)
        return
    end
    manager:ranked_into(species_rows, false)
    local total_pages = math.max(1, math.ceil(#species_rows / 9))
    species_page = clamp(species_page, 0, total_pages - 1)
    gfx.text(string.format("%d SPECIES | %d PRED | %d ENDO", manager.active_count, world.total_predations or 0, world.total_endosymbioses or 0), x + 10, y + 8, 7, 0xb9e9dcff)
    local first = species_page * 9 + 1
    for row = 0, 8 do
        local record = species_rows[first + row]
        if not record then break end
        local yy = y + 29 + row * 40
        local selected_species = selected and selected.species_id == record.id
        gfx.rrect(x + 7, yy, w - 14, 35, 4, selected_species and 0xb53b665c or 0x9b15283a)
        gfx.circle(x + 17, yy + 12, 4, gfx.hsv((record.id * 0.137) % 1, 0.58, 0.95))
        gfx.text(string.sub(record.name, 1, 22), x + 27, yy + 5, 7, 0xd9f3eaff)
        gfx.text(string.format("POP %d  |  BORN %d  |  GEN %d", record.population, record.total_births, record.origin_generation), x + 27, yy + 19, 6, 0x91a8beff)
        add_hit(x + 7, yy, w - 14, 35, "species_select", record.id)
    end
    button(x + 10, y + 405, 62, 22, "PREV", "species_page", -1, species_page > 0)
    button(x + 80, y + 405, 62, 22, "NEXT", "species_page", 1, species_page < total_pages - 1)
    gfx.text(string.format("PAGE %d / %d  |  LIVING LINEAGES; EXTINCT ARCHIVED", species_page + 1, total_pages), x + 10, y + 432, 6, 0x879cb0ff)
end


local function draw_organelle_tab(x, y, w)
    if not selected then
        gfx.text("NO CELL SELECTED", x + 10, y + 10, 8, 0xf2d28bff)
        return
    end
    local organelles = Organelles.initialize(selected)
    gfx.text("ENDOSYMBIOSIS / COMPARTMENTS", x + 9, y + 8, 7, 0xb9e9dcff)
    gfx.text(string.format("MITO-LIKE UNITS %.2f", organelles.mitochondrial_units), x + 9, y + 25, 8, 0xe8bd9bff)
    gfx.text(string.format("TRANSFER EVENTS %d", organelles.gene_transfer_events), x + 9, y + 40, 7, 0x9fb8ccff)
    local membrane_state = selected.membrane_physiology
    if membrane_state then
        gfx.text(string.format("FLUIDITY %.2f  |  PERMEABILITY %.3f", membrane_state.fluidity, membrane_state.permeability), x + 9, y + 82, 6, 0xaec4d8ff)
    end
    gfx.text(string.format("INTEGRATION EVENTS %d", organelles.integration_events), x + 9, y + 54, 7, 0x9fb8ccff)
    gfx.text(string.format("TOTAL PARTNERSHIPS %d", organelles.total_symbioses), x + 9, y + 68, 7, 0x9fb8ccff)
    if #organelles.symbionts == 0 then
        gfx.text("No intracellular symbionts.", x + 9, y + 103, 8, 0xaebed0ff)
        gfx.text("Compatible prey can rarely survive", x + 9, y + 121, 7, 0x8fa9bfff)
        gfx.text("engulfment and enter a long", x + 9, y + 134, 7, 0x8fa9bfff)
        gfx.text("integration pathway.", x + 9, y + 147, 7, 0x8fa9bfff)
    else
        for i, sym in organelles.symbionts do
            local yy = y + 96 + (i - 1) * 76
            gfx.rrect(x + 6, yy, w - 12, 68, 5, 0x9d1b2d3d)
            gfx.text("SYMBIONT " .. tostring(i) .. "  |  " .. sym.stage_name, x + 12, yy + 7, 7, 0xe5c6a2ff)
            gfx.text(string.format("INTEGRATION %.1f%%  |  COPY %.2f", sym.integration, sym.copy_number), x + 12, yy + 22, 6, 0xaec4d8ff)
            gfx.text(string.format("INTEGRITY %.2f  |  GENES %d", sym.integrity, sym.genome_size), x + 12, yy + 36, 6, 0xaec4d8ff)
            gfx.rrect(x + 12, yy + 51, w - 24, 5, 2, 0x26384aff)
            gfx.rrect(x + 12, yy + 51, math.max(2, (w - 24) * clamp(sym.integration / 100, 0, 1)), 5, 2, 0xc88e6aff)
        end
    end
    local cycle = selected.cell_cycle
    if cycle then
        gfx.text("CELL CYCLE: " .. cycle.phase .. " / " .. cycle.checkpoint, x + 9, y + 408, 6, cycle.arrested and 0xf0c47aff or 0x91d9bdff)
        gfx.text(string.format("TRANSLATION CHARGE %.0f%%", (selected.translation_state and selected.translation_state.charge_fraction or 0) * 100), x + 9, y + 425, 7, 0xb8d4e4ff)
    end
end

local function draw_right_panel()
    local x, y, w, h = W - 180, 43, 172, 496
    panel(x, y, w, h, "CELL INSPECTOR")
    local tabs = { "CELL", "DNA", "PRT", "CHEM", "RXN", "SPC", "ORG" }
    local tab_actions = { "CELL", "DNA", "PROTEINS", "CHEM", "REACTIONS", "SPECIES", "ORGANELLES" }
    for i, tab in tabs do
        button(x + 5 + (i - 1) * 24, y + 30, 22, 21, tab, "tab", tab_actions[i], selected_tab == tab_actions[i], true)
    end
    local cy = y + 61
    if selected_tab == "DNA" then draw_dna_tab(x, cy, w)
    elseif selected_tab == "PROTEINS" then draw_protein_tab(x, cy, w)
    elseif selected_tab == "CHEM" then draw_chem_tab(x, cy, w)
    elseif selected_tab == "REACTIONS" then draw_reaction_tab(x, cy, w)
    elseif selected_tab == "SPECIES" then draw_species_tab(x, cy, w)
    elseif selected_tab == "ORGANELLES" then draw_organelle_tab(x, cy, w)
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
    gfx.text(string.format("%d x %d | visible %d / %d", WORLD_W, WORLD_H, visible_cell_count, #world.cells), x + 315, y + 21, 8, 0x99adbfFF)
    gfx.text("DNA -> RNA -> PROTEIN -> ECOLOGY -> DIVISION", x + 440, y + 15, 8, 0x85bbaaFF)
end

local function draw_sim()
    W, H = gfx.size()
    ui_hits = {}
    if microscope_mode then draw_microscope_scene() else draw_world_scene() end
    draw_header()
    draw_left_panel()
    draw_right_panel()
    draw_bottom_bar()
    if paused then
        gfx.rrect(W * 0.5 - 46, 40, 92, 18, 5, 0xb3472532)
        gfx.text("SIM PAUSED", W * 0.5 - 34, 45, 8, 0xffd5a7ff)
    elseif scheduler:is_busy() then
        gfx.rrect(W * 0.5 - 72, 40, 144, 18, 5, 0xb3264b43)
        gfx.text(string.format("SIM TASK  %d SLICES", scheduler.last_resumes), W * 0.5 - 60, 45, 8, 0xa9f0d7ff)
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
    gfx.text("SEQUENCE-DERIVED PROTEIN FUNCTION / ENZYME KINETICS / ECOLOGY / EVOLUTION", (W - gfx.measure("SEQUENCE-DERIVED PROTEIN FUNCTION / ENZYME KINETICS / ECOLOGY / EVOLUTION", 8)) * 0.5, 318, 8, 0x739bb0ff)
    local bx, bw, bh, gap = W * 0.5 - 152, 304, 40, 4
    local menu_y = 334
    draw_menu_button(bx, menu_y, bw, bh, "START FROM SCRATCH", "A vast abiotic ocean. No cells, no inherited life.", "start", "empty", 0x6ca8ffff)
    draw_menu_button(bx, menu_y + (bh + gap), bw, bh, "SEED AN ASEXUAL CELL", "One founder with a variable genome and regulated protein expression.", "start", "founder", 0x60e0bdff)
    draw_menu_button(bx, menu_y + (bh + gap) * 2, bw, bh, "RICH MICROBIAL SOUP", "Eight founders in a nutrient-rich primordial sea.", "start", "rich", 0xffd17cff)
    draw_menu_button(bx, menu_y + (bh + gap) * 3, bw, bh, "SULFUR-RICH VENT WORLD", "Low oxygen, high sulfide, alternative energy niche.", "start", "vent", 0xffd77fff)
    draw_menu_button(bx, menu_y + (bh + gap) * 4, bw, bh, "PREDATOR-PREY ECOSYSTEM", "A rare phagotroph among smaller microbial prey.", "start", "predator", 0xffa17cff)
    gfx.text("Huge world: 4,608 x 3,456  |  38 chemical fields  |  evolving species + predation", (W - gfx.measure("Huge world: 4,608 x 3,456  |  38 chemical fields  |  evolving species + predation", 8)) * 0.5, H - 27, 8, 0x7593a8ff)
end

local function dispatch(action, value)
    if action == "start" then
        if value == "empty" then initialize_world("balanced", 0)
        elseif value == "rich" then initialize_world("rich", 8)
        elseif value == "vent" then initialize_world("vent", 1)
        elseif value == "predator" then initialize_world("predator", 12)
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
    elseif action == "species_page" then
        species_page = math.max(0, species_page + value)
    elseif action == "species_select" then
        for _, cell in world.cells do
            if cell.species_id == value then
                selected = cell
                selected_tab = "CELL"
                notify("Selected representative of " .. (world.species_manager:get(value).name))
                break
            end
        end
    elseif action == "tab" then
        selected_tab = value
        inspect_scroll = 0
    elseif action == "dna_scroll" then
        local max_page = if selected then math.max(0, math.ceil(#selected.dna / 378) - 1) else 0
        inspect_scroll = clamp(inspect_scroll + value, 0, max_page)
    elseif action == "protein_scroll" then
        local max_page = if selected then math.max(0, math.ceil(#selected.proteins / 6) - 1) else 0
        inspect_scroll = clamp(inspect_scroll + value, 0, max_page)
    elseif action == "microscope" then
        if not selected then
            notify("Select a cell first, then open the microscope")
        else
            microscope_mode = not microscope_mode
            microscope_zoom = 1.0
            microscope_pan_x, microscope_pan_y = 0, 0
            dragging = nil
            active_touches = {}
            pinch_distance, pinch_zoom = nil, nil
            notify(microscope_mode and "Microscope engaged: cellular cross-section" or "Returned to world view")
        end
    elseif action == "clear_cells" then
        for _, cell in world.cells do
            if world.species_manager then world.species_manager:unregister(cell) end
        end
        world.cells = {}
        cell_grid:clear()
        dna_grid:clear()
        table.clear(world.dna_pool)
        selected = nil
        scheduler:cancel()
        queued_simulation_dt = 0
        microscope_mode = false
        notify("All cells removed. Chemistry continues to evolve.")
    elseif action == "menu" then
        state = "menu"
        scheduler:cancel()
        queued_simulation_dt = 0
        world = nil
        selected = nil
        cell_grid:clear()
        dna_grid:clear()
        microscope_mode = false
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
        if state == "sim" and microscope_mode then
            active_touches[id] = { x = x, y = y }
            local touch_list = {}
            for touch_id, point in active_touches do
                touch_list[#touch_list + 1] = { id = touch_id, x = point.x, y = point.y }
            end
            if #touch_list >= 2 then
                local a, b = touch_list[1], touch_list[2]
                pinch_distance = math.max(1, math.sqrt(distance2(a.x, a.y, b.x, b.y)))
                pinch_zoom = microscope_zoom
                dragging = nil
            else
                dragging = { id = id, x = x, y = y }
            end
        elseif state == "sim" then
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
                    pinch_zoom = if microscope_mode then microscope_zoom else camera_zoom
                    dragging = nil
                    return
                end
                local best, best_d2 = nil, 26 * 26 / (camera_zoom * camera_zoom)
                local pick_radius = math.sqrt(best_d2) + 18
                cell_grid:query_radius_into(wx, wy, pick_radius, hit_candidates)
                for _, cell in hit_candidates do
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
                if microscope_mode then
                    microscope_zoom = clamp(pinch_zoom * current_distance / pinch_distance, 0.65, 24.0)
                else
                    camera_zoom = clamp(pinch_zoom * current_distance / pinch_distance, 0.12, 1.25)
                end
                dragging = nil
            elseif dragging and dragging.id == id then
                local dx, dy = x - dragging.x, y - dragging.y
                if microscope_mode then
                    local pan_limit_x = W * (0.42 + microscope_zoom * 0.30)
                    local pan_limit_y = H * (0.42 + microscope_zoom * 0.30)
                    microscope_pan_x = clamp(microscope_pan_x + dx, -pan_limit_x, pan_limit_x)
                    microscope_pan_y = clamp(microscope_pan_y + dy, -pan_limit_y, pan_limit_y)
                else
                    camera_x = clamp(camera_x - dx / camera_zoom, W / (2 * camera_zoom) * 0.35, WORLD_W - W / (2 * camera_zoom) * 0.35)
                    camera_y = clamp(camera_y - dy / camera_zoom, H / (2 * camera_zoom) * 0.35, WORLD_H - H / (2 * camera_zoom) * 0.35)
                end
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
        if state == "sim" and microscope_mode then
            microscope_mode = false
            microscope_zoom = 1.0
            microscope_pan_x, microscope_pan_y = 0, 0
            dragging = nil
            active_touches = {}
            pinch_distance, pinch_zoom = nil, nil
        elseif state == "sim" then
            state = "menu"
            scheduler:cancel()
            queued_simulation_dt = 0
            world = nil
            selected = nil
            cell_grid:clear()
            dna_grid:clear()
            microscope_mode = false
        else
            engine.quit()
        end
    elseif state == "sim" then
        if name == "space" then paused = not paused
        elseif name == "m" then
            if selected then
                microscope_mode = not microscope_mode
                microscope_zoom = 1.0
                microscope_pan_x, microscope_pan_y = 0, 0
                dragging = nil
                active_touches = {}
                pinch_distance, pinch_zoom = nil, nil
            end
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
            local tabs = { "CELL", "DNA", "PROTEINS", "CHEM", "REACTIONS", "SPECIES", "ORGANELLES" }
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
        if microscope_mode then
            microscope_zoom = clamp(microscope_zoom * (wy > 0 and 1.16 or 0.862), 0.65, 24.0)
        else
            camera_zoom = clamp(camera_zoom * (wy > 0 and 1.12 or 0.89), 0.12, 1.25)
        end
    end
    if state == "sim" and not paused then
        simulate(math.min(dt, 0.05) * speeds[speed_index])
    end
    if state == "sim" then pump_simulation_jobs() end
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
