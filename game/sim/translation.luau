--!strict
-- Ribosome/tRNA charging and elongation-capacity proxy.
-- Twenty amino-acid pools are represented independently to create codon/composition costs.
local Translation = {}
local AA = "ACDEFGHIKLMNPQRSTVWY"

local function clamp(v, lo, hi)
    return math.clamp(v, lo, hi)
end

local function build_demand(sequence)
    local demand = table.create(20, 0)
    local total = math.max(1, #sequence)
    for i = 1, #sequence do
        local residue = string.sub(sequence, i, i)
        local index = string.find(AA, residue, 1, true)
        if index then demand[index] += 1 / total end
    end
    return demand
end

function Translation.initialize(cell)
    cell.translation_state = {
        charged = table.create(20, 0.52),
        demand = table.create(20, 0),
        total_ribosomes = math.max(2, math.floor((cell.ribosome_capacity or 0.8) * 18)),
        active_ribosomes = 0,
        charge_fraction = 0.52,
        elongation_load = 0,
        initiation_limited = false,
    }
    for i = 1, 20 do cell.translation_state.charged[i] = 0.52 end
end

function Translation.begin_step(cell, dt)
    if not cell.translation_state then Translation.initialize(cell) end
    local state = cell.translation_state
    local traits = cell.traits or {}
    local amino_signal = clamp((cell.stores.amino or 0) / 0.42, 0, 1)
    local magnesium_signal = clamp((cell.stores.Mg or 0) / 0.10, 0, 1)
    local energy_signal = clamp((cell.energy or 0) / 55, 0, 1)
    local charging_capacity = clamp(0.08 + (traits.trna_charging or 0) * 0.22 + (traits.translation or 0) * 0.08, 0.04, 0.8)
    local total = 0
    for i = 1, 20 do
        local charged = state.charged[i]
        local charge_rate = charging_capacity * amino_signal * magnesium_signal * energy_signal
        local deacylation = 0.035 + state.elongation_load * 0.025
        charged = clamp(charged + dt * (charge_rate * (1 - charged) - deacylation * charged), 0, 1)
        state.charged[i] = charged
        total += charged
    end
    state.charge_fraction = total / 20
    state.total_ribosomes = math.max(2, math.floor((cell.ribosome_capacity or 0.5) * 22 + (traits.translation or 0) * 5))
    state.active_ribosomes = math.min(state.total_ribosomes, math.floor(state.total_ribosomes * state.charge_fraction))
    state.initiation_limited = state.charge_fraction < 0.22 or state.active_ribosomes < 2
    state.elongation_load *= math.max(0, 1 - dt * 0.9)
    return state.charge_fraction
end

function Translation.elongate(cell, gene, base_rate, dt)
    local state = cell.translation_state
    if not state then return base_rate end
    if gene.codon_demand == nil then
        gene.codon_demand = build_demand(gene.protein and gene.protein.sequence or "")
    end
    local demand = gene.codon_demand
    local charge = state.charge_fraction
    local weighted_charge = 0
    for i = 1, 20 do weighted_charge += (demand[i] or 0) * (state.charged[i] or charge) end
    local ribosome_limit = clamp(state.active_ribosomes / math.max(1, state.total_ribosomes * 0.60), 0.08, 1)
    local occupancy = clamp(gene.ribosome_occupancy or 0, 0, 1)
    local rate = base_rate * clamp(weighted_charge / 0.55, 0.05, 1.25) * ribosome_limit * (1 - occupancy * 0.36)
    local load = math.min(1, rate * dt * (gene.protein and gene.protein.length or 60) * 0.006)
    gene.ribosome_occupancy = clamp(occupancy + load - dt * 0.12, 0, 1)
    state.elongation_load = clamp(state.elongation_load + load * 0.08, 0, 2)
    local amino_cost = rate * dt * (gene.protein and gene.protein.length or 60) * 0.000035
    cell.stores.amino = math.max(0, (cell.stores.amino or 0) - amino_cost)
    cell.energy = math.max(0, (cell.energy or 0) - rate * dt * 0.0018)
    return rate
end

function Translation.partition(parent, child)
    local source = parent.translation_state
    local target = child.translation_state
    if not source or not target then return end
    for i = 1, 20 do
        target.charged[i] = source.charged[i]
    end
    target.total_ribosomes = math.max(2, math.floor(source.total_ribosomes * 0.48))
    source.total_ribosomes = math.max(2, math.floor(source.total_ribosomes * 0.52))
    target.active_ribosomes = math.floor(target.total_ribosomes * target.charge_fraction)
    source.active_ribosomes = math.floor(source.total_ribosomes * source.charge_fraction)
end

return Translation
