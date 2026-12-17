--!strict
-- Compartment and endosymbiosis model for PRIMORDIA v8.
-- These are mesoscale organelle proxies, not molecularly resolved structures.
local Organelles = {}

local function clamp(v, lo, hi)
    return math.clamp(v, lo, hi)
end

local function clone_gene(gene)
    local copy = {}
    for key, value in gene do
        if type(value) == "table" then
            copy[key] = table.clone(value)
        else
            copy[key] = value
        end
    end
    return copy
end

local function clone_symbiont(sym)
    local copy = {}
    for key, value in sym do
        if key == "genes" then
            local genes = {}
            for i, gene in value do genes[i] = clone_gene(gene) end
            copy.genes = genes
        elseif key == "traits" or key == "matrix" then
            copy[key] = table.clone(value)
        else
            copy[key] = value
        end
    end
    return copy
end

function Organelles.initialize(cell)
    if cell.organelles then return cell.organelles end
    local traits = cell.traits or {}
    cell.organelles = {
        symbionts = {},
        pending_transfers = {},
        peroxisome_capacity = clamp(0.25 + (traits.antioxidant or 0) * 0.22, 0.1, 1.8),
        lysosome_capacity = clamp(0.15 + (traits.lysosomal_digestion or 0) * 0.35, 0.1, 2.0),
        endomembrane_capacity = clamp(0.2 + (traits.membrane or 0) * 0.18, 0.1, 1.4),
        lysosomes = { lumen_pH = 6.2, maturation_rate = 0.3, cargo_load = 0 },
        endoplasmic_reticulum = { folding_load = 0.08, capacity = 0.65 + (traits.folding or 0) * 0.22, unfolded_response = 0 },
        golgi = { vesicle_pool = 0.15, trafficking_rate = 0 },
        peroxisomes = { redox_capacity = clamp(0.25 + (traits.antioxidant or 0) * 0.24, 0.1, 1.8), activity = 0 },
        mitochondrial_units = 0,
        gene_transfer_events = 0,
        integration_events = 0,
        total_symbioses = 0,
    }
    return cell.organelles
end

function Organelles.try_capture(host, prey)
    local organelles = Organelles.initialize(host)
    local ht = host.traits or {}
    local pt = prey.traits or {}
    if #organelles.symbionts >= 4 then return false end

    -- A plausible aerobic bacterial endosymbiont is required. The host must also
    -- possess a retention/trafficking phenotype; ordinary engulfment still digests prey.
    local aerobic = clamp((pt.oxygen or 0) * 0.58 + (pt.respiration or 0) * 0.42, 0, 2)
    local retention = ht.symbiosis_retention or 0
    local import = ht.organelle_import or 0
    local maturation = ht.phagosome_maturation or 0
    local antioxidant = ht.antioxidant or 0
    if aerobic < 0.42 or retention < 0.18 or import < 0.08 then return false end

    local compatibility = clamp(0.35 + retention * 0.23 + import * 0.18
        + maturation * 0.09 + antioxidant * 0.07 - (host.protein_damage or 0) * 0.18, 0, 1)
    local establishment = clamp((retention * 0.045 + import * 0.040 + maturation * 0.018)
        * compatibility * clamp(aerobic, 0.35, 1.2), 0, 0.19)
    if math.random() >= establishment then return false end

    local genes = {}
    for i, gene in (prey.genes or {}) do genes[i] = clone_gene(gene) end
    local traits = {}
    for key, value in pt do traits[key] = value end
    local sym = {
        stage = 1,
        stage_name = "endosymbiont",
        integration = 0,
        integrity = clamp(0.72 + (prey.health or 0.5) * 0.22, 0.35, 1),
        copy_number = 1.0,
        genes = genes,
        traits = traits,
        genome_size = #genes,
        transferred = {},
        transfer_clock = 16 + math.random() * 24,
        reduction_clock = 26 + math.random() * 20,
        matrix = { pyruvate = 0.02, acetylCoA = 0.01, nadh = 0.12, fadh2 = 0.04, adp = 0.6, proton_gradient = 0.32 },
        cristae = clamp(0.3 + (pt.respiration or 0) * 0.12, 0.2, 1.5),
        age = 0,
        source_species_id = prey.species_id,
        source_generation = prey.generation or 0,
        mutations = 0,
    }
    organelles.symbionts[#organelles.symbionts + 1] = sym
    organelles.total_symbioses += 1
    return true
end

local function select_transfer_gene(sym, host)
    local host_traits = host.traits or {}
    local best_gene = nil
    local best_score = 0.28
    for _, gene in sym.genes do
        local scores = gene.protein and gene.protein.function_scores or {}
        local score = math.max(scores.respiration or 0, scores.oxygen or 0,
            scores.pyruvate_oxidation or 0, scores.tca_cycle or 0,
            scores.antioxidant or 0, scores.membrane or 0)
        local host_has_function = false
        for _, trait in { "respiration", "oxygen", "pyruvate_oxidation", "tca_cycle", "antioxidant", "membrane" } do
            if (scores[trait] or 0) >= score and (host_traits[trait] or 0) >= 0.55 then
                host_has_function = true
                break
            end
        end
        if score > best_score and not host_has_function and not gene.is_plasmid then
            best_score = score
            best_gene = gene
        end
    end
    return best_gene
end

function Organelles.update(cell, dt, oxygen, aerobic_fraction)
    local organelles = Organelles.initialize(cell)
    local traits = cell.traits or {}
    organelles.peroxisome_capacity = clamp(0.25 + (traits.antioxidant or 0) * 0.22, 0.1, 1.8)
    organelles.lysosome_capacity = clamp(0.15 + (traits.lysosomal_digestion or 0) * 0.35, 0.1, 2.0)
    organelles.endomembrane_capacity = clamp(0.2 + (traits.membrane or 0) * 0.18, 0.1, 1.4)
    organelles.endoplasmic_reticulum.capacity = 0.65 + (traits.folding or 0) * 0.22
    local total_atp = 0
    local mito_units = 0
    local transfers = organelles.pending_transfers

    -- Eukaryote-like endomembrane/proteostasis compartments are phenotype-gated.
    local er = organelles.endoplasmic_reticulum
    local folding_capacity = (traits.folding or 0) * 0.018 + (traits.organelle_import or 0) * 0.006
    local translation_load = cell.translation_state and cell.translation_state.elongation_load or 0
    er.folding_load = clamp(er.folding_load + dt * (translation_load * 0.0035 - folding_capacity), 0, 2)
    er.unfolded_response = clamp((er.folding_load - er.capacity) * 1.6, 0, 1)
    if er.unfolded_response > 0 then
        cell.protein_damage = clamp((cell.protein_damage or 0) + dt * er.unfolded_response * 0.00018, 0, 1)
    else
        cell.protein_damage = math.max(0, (cell.protein_damage or 0) - dt * (traits.folding or 0) * 0.000035)
    end

    local perox = organelles.peroxisomes
    local perox_activity = clamp(perox.redox_capacity * (traits.antioxidant or 0) * 0.18, 0, 0.16)
    local perox_detox = math.min(cell.ros or 0, dt * perox_activity * (0.4 + (cell.nadph or 0) * 0.35))
    cell.ros = math.max(0, (cell.ros or 0) - perox_detox)
    cell.nadph = math.max(0, (cell.nadph or 0) - perox_detox * 0.12)
    perox.activity = perox_activity

    local autophagy = clamp(traits.autophagy or 0, 0, 2)
    local recycle = math.min(cell.protein_damage or 0, dt * autophagy * 0.00012)
    cell.protein_damage = math.max(0, (cell.protein_damage or 0) - recycle)
    cell.stores.amino = clamp((cell.stores.amino or 0) + recycle * 0.11, 0, 3)
    cell.energy = math.max(0, (cell.energy or 0) - recycle * 0.8)

    local golgi = organelles.golgi
    golgi.trafficking_rate = clamp((traits.membrane or 0) * (traits.organelle_import or 0) * 0.025, 0, 0.08)
    golgi.vesicle_pool = clamp(golgi.vesicle_pool + dt * (golgi.trafficking_rate - 0.0012), 0, 2)

    for i = #organelles.symbionts, 1, -1 do
        local sym = organelles.symbionts[i]
        sym.age += dt
        local retention = traits.symbiosis_retention or 0
        local import = traits.organelle_import or 0
        local digestion = traits.lysosomal_digestion or 0
        local host_stress = (cell.ros or 0) + (cell.protein_damage or 0) * 0.7
        sym.integrity = clamp(sym.integrity + dt * (retention * 0.0007 + import * 0.00035)
            - dt * math.max(0, digestion - retention * 0.65 - 0.35) * 0.002
            - dt * host_stress * 0.00035, 0, 1)

        if sym.integrity < 0.12 then
            -- Failed partnerships become digestible biomass, not invisible energy.
            cell.stores.C = clamp(cell.stores.C + 0.08 * sym.copy_number, 0, 18)
            cell.stores.N = clamp(cell.stores.N + 0.025 * sym.copy_number, 0, 5)
            table.remove(organelles.symbionts, i)
        else
            local t = sym.traits
            local number = sym.copy_number
            local respiratory = clamp((t.oxygen or 0) * 0.45 + (t.respiration or 0) * 0.55, 0, 1.5)
            local pyruvate_in = math.min(cell.metabolites.pyruvate or 0,
                dt * (0.008 + (traits.organelle_import or 0) * 0.012) * number)
            cell.metabolites.pyruvate = math.max(0, (cell.metabolites.pyruvate or 0) - pyruvate_in)
            sym.matrix.pyruvate = clamp(sym.matrix.pyruvate + pyruvate_in, 0, 2)

            local pdh = math.min(sym.matrix.pyruvate, dt * (0.004 + (t.pyruvate_oxidation or 0) * 0.018) * number)
            sym.matrix.pyruvate -= pdh
            sym.matrix.acetylCoA = clamp(sym.matrix.acetylCoA + pdh * 0.88, 0, 2)
            sym.matrix.nadh = clamp(sym.matrix.nadh + pdh * 0.42, 0, 2)

            local tca = math.min(sym.matrix.acetylCoA, dt * (0.003 + (t.tca_cycle or 0) * 0.016) * number)
            sym.matrix.acetylCoA -= tca
            sym.matrix.nadh = clamp(sym.matrix.nadh + tca * 1.9, 0, 2)
            sym.matrix.fadh2 = clamp(sym.matrix.fadh2 + tca * 0.42, 0, 1)
            sym.matrix.adp = clamp(sym.matrix.adp + tca * 0.3, 0, 2)

            local oxygen_share = clamp((sym.stage / 3) * 0.34, 0.05, 0.34)
            local o2_flux = math.min(math.max(0, oxygen) * oxygen_share,
                sym.matrix.nadh * dt * (0.06 + respiratory * 0.12) * number,
                dt * (0.008 + respiratory * 0.038) * number)
            local fadh_flux = math.min(sym.matrix.fadh2, dt * (0.012 + respiratory * 0.035) * number * clamp(aerobic_fraction, 0, 1))
            sym.matrix.nadh = math.max(0, sym.matrix.nadh - o2_flux * 1.8)
            sym.matrix.fadh2 = math.max(0, sym.matrix.fadh2 - fadh_flux)
            local proton_pump = (o2_flux * 2.4 + fadh_flux * 1.1) * sym.cristae
            sym.matrix.proton_gradient = clamp(sym.matrix.proton_gradient + proton_pump - dt * 0.012, 0, 1.5)
            local atp = math.min(sym.matrix.adp, sym.matrix.proton_gradient * dt * (0.025 + respiratory * 0.055) * number)
            sym.matrix.adp = math.max(0, sym.matrix.adp - atp)
            sym.matrix.proton_gradient = math.max(0, sym.matrix.proton_gradient - atp * 0.8)
            total_atp += atp * 12.0 * sym.integrity

            sym.integration = clamp(sym.integration + dt * (0.018 + retention * 0.022 + import * 0.016)
                * sym.integrity * (0.65 + clamp(aerobic_fraction, 0, 1) * 0.35), 0, 100)
            if sym.stage == 1 and sym.integration >= 18 then
                sym.stage = 2
                sym.stage_name = "proto-organelle"
                organelles.integration_events += 1
            elseif sym.stage == 2 and sym.integration >= 58 and import > 0.12 then
                sym.stage = 3
                sym.stage_name = "mitochondrion-like"
                organelles.integration_events += 1
            end

            if sym.stage >= 3 then
                mito_units += number
                local division_drive = traits.organelle_division or 0
                if cell.energy > 18 and division_drive > 0.12 and number < 8 then
                    sym.copy_number = math.min(8, number + dt * division_drive * 0.0009 * sym.integrity)
                end
            end

            sym.transfer_clock -= dt
            if sym.stage >= 2 and sym.transfer_clock <= 0 then
                local gene = select_transfer_gene(sym, cell)
                if gene and #transfers < 4 then
                    transfers[#transfers + 1] = clone_gene(gene)
                    sym.transferred[#sym.transferred + 1] = gene.role
                    organelles.gene_transfer_events += 1
                    sym.transfer_clock = 38 + math.random() * 30
                else
                    sym.transfer_clock = 24 + math.random() * 20
                end
            end

            sym.reduction_clock -= dt
            if sym.stage >= 2 and sym.reduction_clock <= 0 and #sym.genes > 5 then
                local removable = nil
                for j, gene in sym.genes do
                    if gene.role ~= "replication" and gene.role ~= "translation" and gene.role ~= "oxygen_use" and gene.role ~= "respiration" then
                        removable = j
                        break
                    end
                end
                if removable then
                    table.remove(sym.genes, removable)
                    sym.genome_size = #sym.genes
                end
                sym.reduction_clock = 70 + math.random() * 60
            end
            if sym.stage == 1 then
                sym.matrix.proton_gradient = clamp(sym.matrix.proton_gradient - dt * 0.002, 0, 1.5)
            end
        end
    end

    organelles.mitochondrial_units = mito_units
    local respiratory_share = clamp(mito_units / 7.0, 0, 0.48)
    return total_atp, respiratory_share
end

function Organelles.drain_transfers(cell)
    return Organelles.initialize(cell).pending_transfers
end

function Organelles.clear_transfers(cell)
    table.clear(Organelles.initialize(cell).pending_transfers)
end

function Organelles.partition(parent, child)
    local source = Organelles.initialize(parent)
    local target = Organelles.initialize(child)
    for _, sym in source.symbionts do
        local amount = sym.copy_number * 0.48
        sym.copy_number *= 0.52
        if amount > 0.02 then
            local daughter = clone_symbiont(sym)
            daughter.copy_number = amount
            target.symbionts[#target.symbionts + 1] = daughter
        end
    end
    source.mitochondrial_units *= 0.52
    target.gene_transfer_events = source.gene_transfer_events
    target.integration_events = source.integration_events
    target.total_symbioses = source.total_symbioses
end

function Organelles.draw(cell, cx, cy, radius)
    local organelles = cell.organelles
    if not organelles or #organelles.symbionts == 0 then return end
    local total = 0
    for _, sym in organelles.symbionts do
        local units = math.max(1, math.ceil(sym.copy_number))
        for n = 1, units do
            total += 1
            local angle = ((cell.id * 0.71 + total * 2.399) % (math.pi * 2))
            local orbit = radius * (0.24 + ((total * 0.17) % 0.28))
            local x = cx + math.cos(angle) * orbit
            local y = cy + math.sin(angle) * orbit * 0.76
            local size = math.max(2.0, radius * 0.075)
            local color = if sym.stage >= 3 then 0xc77a58ff else if sym.stage == 2 then 0xb89a63ff else 0x8c9c82ff
            gfx.circle(x, y, size, color)
            gfx.ring(x, y, size, 1, 0xe8c39bff)
            gfx.line(x - size * 0.55, y, x - size * 0.15, y - size * 0.25, 1, 0x6b4a43ff)
            gfx.line(x - size * 0.15, y - size * 0.25, x + size * 0.25, y + size * 0.22, 1, 0x6b4a43ff)
        end
    end
end

function Organelles.stage_label(stage)
    if stage >= 3 then return "mitochondrion-like" end
    if stage == 2 then return "proto-organelle" end
    return "endosymbiont"
end

return Organelles
