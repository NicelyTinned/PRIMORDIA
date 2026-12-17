--!strict
-- Lipid adaptation, permeability, ion-gradient maintenance and osmotic homeostasis.
-- This is a membrane-level physiological approximation, separate from the visual cortex mesh.
local MembranePhysiology = {}

local function clamp(v, lo, hi)
    return math.clamp(v, lo, hi)
end

function MembranePhysiology.initialize(cell)
    if cell.membrane_physiology then return cell.membrane_physiology end
    cell.membrane_physiology = {
        saturated_fraction = 0.48,
        unsaturated_fraction = 0.42,
        sterol_fraction = 0.10,
        fluidity = 0.72,
        permeability = 0.055,
        integrity = 0.96,
        lipid_mass = 0.58,
        ion_gradient = 0.42,
        osmotic_balance = 0,
        pump_load = 0,
    }
    return cell.membrane_physiology
end

function MembranePhysiology.partition(parent, child)
    local source = MembranePhysiology.initialize(parent)
    local target = MembranePhysiology.initialize(child)
    for key, value in source do target[key] = value end
    source.lipid_mass *= 0.52
    target.lipid_mass *= 0.48
    source.integrity = clamp(source.integrity, 0, 1)
    target.integrity = source.integrity
end

function MembranePhysiology.update(cell, dt, temperature, external_k, external_ca)
    local state = MembranePhysiology.initialize(cell)
    local traits = cell.traits or {}
    local remodel = traits.lipid_remodeling or 0
    local membrane = traits.membrane or 0
    local k_pump = traits.potassium or 0
    local ca_regulator = traits.calcium or 0
    local energy_signal = clamp((cell.energy or 0) / 60, 0, 1)
    local lipid_supply = clamp((cell.stores.lipid or 0) / 0.35, 0, 1)

    -- Homeoviscous adaptation: low temperature favors unsaturated tails; high
    -- temperature favors saturation and sterol-like rigidity.
    local target_unsaturated = clamp(0.43 + (24 - temperature) * 0.006 - (temperature - 30) * 0.002, 0.22, 0.68)
    local remodel_rate = dt * (0.002 + remodel * 0.006) * lipid_supply
    state.unsaturated_fraction += (target_unsaturated - state.unsaturated_fraction) * clamp(remodel_rate, 0, 0.08)
    state.saturated_fraction = clamp(0.90 - state.unsaturated_fraction - state.sterol_fraction, 0.12, 0.68)
    state.sterol_fraction = clamp(state.sterol_fraction + dt * (membrane * 0.0002 - 0.00004), 0.04, 0.22)

    state.fluidity = clamp(0.55 + state.unsaturated_fraction * 0.68 - state.saturated_fraction * 0.27
        + (temperature - 24) * 0.009, 0.22, 1.25)
    local damage = (cell.protein_damage or 0) * 0.00020 + (cell.ros or 0) * 0.00008
        + math.abs(state.fluidity - 0.72) * 0.00010
    state.integrity = clamp(state.integrity + dt * (membrane * 0.00012 + remodel * 0.00008 - damage), 0, 1)
    state.permeability = clamp(0.035 + (1 - state.integrity) * 0.22
        + math.abs(state.fluidity - 0.72) * 0.025, 0.025, 0.34)

    -- ATP-dependent ion pumping counteracts passive leak. These pools are
    -- normalized cytosolic reserves rather than literal molar concentrations.
    local pump_drive = dt * (k_pump * 0.004 + membrane * 0.0015 + ca_regulator * 0.001) * energy_signal
    local k_leak = dt * state.permeability * math.max(0, (cell.stores.K or 0) - (external_k or 0) * 0.035)
    local ca_leak = dt * state.permeability * math.max(0, (external_ca or 0) * 0.04 - (cell.stores.Ca or 0))
    state.ion_gradient = clamp(state.ion_gradient + pump_drive - k_leak * 0.12 - ca_leak * 0.08, 0, 1.5)
    cell.stores.K = clamp((cell.stores.K or 0) - k_leak + pump_drive * 0.20, 0, 3.0)
    cell.stores.Ca = clamp((cell.stores.Ca or 0) + ca_leak - pump_drive * 0.035, 0, 1.5)
    cell.membrane_potential = clamp((cell.proton_gradient or 0) * 0.72 + state.ion_gradient * 0.28, 0.02, 1.5)

    local external_osmotic = (external_k or 0) * 0.001 + (external_ca or 0) * 0.0015
    local internal_osmotic = (cell.stores.K or 0) * 0.045 + (cell.stores.N or 0) * 0.022
        + (cell.stores.C or 0) * 0.006
    state.osmotic_balance = clamp(external_osmotic - internal_osmotic, -1.5, 1.5)
    local water_flux = dt * state.permeability * state.osmotic_balance * 0.025
    cell.stores.water = clamp((cell.stores.water or 0) + water_flux, 0, 8)
    cell.osmotic_stress = clamp(math.abs(state.osmotic_balance) * 0.0025 + (1 - state.integrity) * 0.004, 0, 0.03)

    local lipid_use = dt * (membrane * 0.0012 + remodel * 0.0008)
    cell.stores.lipid = math.max(0, (cell.stores.lipid or 0) - lipid_use)
    state.lipid_mass = clamp(state.lipid_mass + lipid_supply * lipid_use * 0.45 - dt * 0.00008, 0.08, 2.0)
    state.pump_load = pump_drive * 2.5
    cell.energy = math.max(0, (cell.energy or 0) - pump_drive * 0.18 - lipid_use * 0.45)
    return damage
end

return MembranePhysiology
