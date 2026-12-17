--!strict
-- Sequence-derived transcription-factor/operator network.
-- Binding is an abstract recognition model, not a structural DNA-protein simulation.
local RegulatoryNetwork = {}

local function clamp(v, lo, hi)
    return math.clamp(v, lo, hi)
end

local function match_fraction(a, b)
    local n = math.min(#a, #b)
    if n == 0 then return 0 end
    local matches = 0
    for i = 1, n do
        if string.sub(a, i, i) == string.sub(b, i, i) then matches += 1 end
    end
    return matches / n
end

function RegulatoryNetwork.compile(cell)
    local genes = cell.genes or {}
    local regulators = {}
    for i, gene in genes do
        local score = gene.protein and gene.protein.function_scores.transcription_regulator or 0
        if score > 0.08 then
            local motif = string.sub(gene.dna or "", 7, 14)
            regulators[#regulators + 1] = { index = i, motif = motif, score = score }
        end
    end

    local edges = {}
    for target_index, target in genes do
        local operator = target.operator_dna or ""
        local operator_motif = string.sub(operator, 2, 9)
        local polarity = 0
        for i = 1, #operator do
            local base = string.sub(operator, i, i)
            if base == "A" or base == "T" then polarity += 1 else polarity -= 1 end
        end
        for _, regulator in regulators do
            if regulator.index ~= target_index then
                local affinity = match_fraction(operator_motif, regulator.motif)
                if affinity >= 0.25 then
                    edges[#edges + 1] = {
                        regulator_index = regulator.index,
                        target_index = target_index,
                        affinity = affinity,
                        activation = polarity >= 0,
                    }
                end
            end
        end
    end
    cell.regulatory_network = edges
    cell.regulatory_revision = cell.genome_revision or 0
    cell.regulatory_signals = cell.regulatory_signals or table.create(#genes, 1)
    return edges
end

function RegulatoryNetwork.update(cell, chem, dt)
    if cell.regulatory_revision ~= (cell.genome_revision or 0) or cell.regulatory_network == nil then
        RegulatoryNetwork.compile(cell)
    end
    local genes = cell.genes or {}
    local signals = cell.regulatory_signals
    for i = 1, #genes do signals[i] = 1 end
    for _, edge in cell.regulatory_network do
        local regulator = genes[edge.regulator_index]
        local target = genes[edge.target_index]
        if regulator and target then
            local amount = (regulator.protein_amount or 0) * (regulator.expression or 0)
            local active = amount ^ 2 / (0.28 + amount ^ 2)
            local occupancy = active * edge.affinity * (regulator.protein.function_scores.transcription_regulator or 0)
            if edge.activation then
                signals[edge.target_index] += occupancy * 0.58
            else
                signals[edge.target_index] -= occupancy * 0.62
            end
        end
    end
    for i, gene in genes do
        local signal = signals[i] or 1
        local sensor = chem[gene.sensor] or 0
        local adaptation = clamp(sensor / 100, 0, 1)
        gene.regulator_occupancy = clamp((gene.regulator_occupancy or 0) + (adaptation * signal - (gene.regulator_occupancy or 0)) * clamp(dt * 0.7, 0, 0.3), 0, 2)
        signals[i] = clamp(signal, 0.12, 1.9)
    end
    return signals
end

return RegulatoryNetwork
