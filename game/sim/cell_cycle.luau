--!strict
-- Cell-cycle state machine with G1/S and G2/M checkpoint gates.
local CellCycle = {}

local function clamp(v, lo, hi)
    return math.clamp(v, lo, hi)
end

function CellCycle.initialize(cell)
    cell.cell_cycle = {
        phase = "G1",
        checkpoint = "growth / nutrient",
        arrested = false,
        arrest_time = 0,
        last_gate = 0.0,
        phase_age = 0,
        completed_cycles = 0,
    }
end

function CellCycle.update(cell, dt, nutrient_factor, energy_factor, thermal_stress)
    if not cell.cell_cycle then CellCycle.initialize(cell) end
    local state = cell.cell_cycle
    state.phase_age += dt
    local dna_damage = 1 - (cell.dna_integrity or 1)
    local health = cell.health or 0
    local stress = (cell.ros or 0) * 0.24 + (cell.protein_damage or 0) * 0.30 + (thermal_stress or 0) * 110
    local gate = 1
    state.checkpoint = "clear"

    if cell.replication_progress < 0.02 then
        state.phase = "G1"
        if (cell.biomass or 0) < 1.08 or nutrient_factor < 0.20 then
            gate = 0.12
            state.checkpoint = "G1: size / nutrients"
        elseif energy_factor < 0.30 then
            gate = 0.22
            state.checkpoint = "G1: energy"
        end
    elseif cell.replication_progress < 0.98 then
        state.phase = "S"
        if dna_damage > 0.24 or health < 0.25 then
            gate = 0.08
            state.checkpoint = "S: DNA damage"
        elseif nutrient_factor < 0.14 or energy_factor < 0.18 then
            gate = 0.20
            state.checkpoint = "S: precursor / ATP"
        end
    elseif cell.septum_progress < 0.94 then
        state.phase = "G2"
        if cell.biomass < 1.70 or cell.stores.lipid < 0.06 then
            gate = 0.16
            state.checkpoint = "G2: membrane mass"
        elseif stress > 0.85 or health < 0.35 then
            gate = 0.12
            state.checkpoint = "G2: stress"
        end
    else
        state.phase = "M"
        if energy_factor < 0.24 or health < 0.30 then
            gate = 0.14
            state.checkpoint = "M: division checkpoint"
        end
    end

    state.arrested = gate < 0.25
    if state.arrested then state.arrest_time += dt else state.arrest_time = math.max(0, state.arrest_time - dt * 0.5) end
    state.last_gate = clamp(gate, 0.05, 1)
    return state.last_gate
end

function CellCycle.reset(cell)
    local completed = cell.cell_cycle and (cell.cell_cycle.completed_cycles or 0) + 1 or 1
    CellCycle.initialize(cell)
    cell.cell_cycle.completed_cycles = completed
end

return CellCycle
