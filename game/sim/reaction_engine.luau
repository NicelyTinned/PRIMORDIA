--!strict
-- Reusable intracellular reaction executor. Fluxes are written into cell-owned
-- storage to avoid allocating a new map for every cell on every chemistry tick.
local ReactionEngine = {}

function ReactionEngine.step(cell, dt, network, clamp_fn, michaelis_menten)
    local pools = cell.metabolites
    local traits = cell.traits
    local total_atp, total_nadh, total_fadh2, total_gtp, total_flux = 0, 0, 0, 0, 0
    local fluxes = cell.last_reactions
    if fluxes == nil then
        fluxes = {}
        cell.last_reactions = fluxes
    else
        table.clear(fluxes)
    end
    local damage_factor = clamp_fn(1 - cell.protein_damage * 0.72, 0.12, 1)
    local thermal_factor = math.exp(-((cell.temperature - 30) / 34) ^ 2)

    for _, reaction in network do
        local substrate = pools[reaction.substrate] or 0
        local enzyme = traits[reaction.trait] or 0
        if substrate > 0.0001 and enzyme > 0.015 then
            local co_substrate = reaction.co_substrate and (pools[reaction.co_substrate] or 0) or math.huge
            local cofactor_gate = 1
            if reaction.cofactor == "coa" then
                cofactor_gate = clamp_fn((cell.coa + 0.02) / 0.25, 0.02, 1)
                if reaction.cofactor_cost then
                    cofactor_gate = math.min(cofactor_gate, (cell.coa + 0.001) / reaction.cofactor_cost)
                end
            end
            if reaction.requires_fad then
                cofactor_gate = math.min(cofactor_gate, clamp_fn((cell.fad or 0) / 0.12, 0, 1))
            end

            local kinetics = cell.kinetics and cell.kinetics[reaction.trait]
            local km_factor = kinetics and kinetics.km_factor or 1.0
            local ph_optimum = kinetics and kinetics.ph_optimum or 7.25
            local turnover = kinetics and kinetics.turnover or 0.45
            local enzyme_term = (enzyme * turnover) / (0.22 + enzyme * turnover)
            local ph_factor = math.exp(-((cell.pH - ph_optimum) / 1.45) ^ 2)
            local redox_gate = 1
            if reaction.name == "Lactate fermentation" then
                redox_gate = clamp_fn((cell.nadh + 0.08) / 0.62, 0.04, 1)
            elseif reaction.name == "Lactate oxidation" then
                redox_gate = clamp_fn((cell.nadplus + 0.08) / 0.72, 0.04, 1)
            end

            local km = math.max(0.025, reaction.km * km_factor)
            local flux = dt * reaction.vmax * enzyme_term
                * michaelis_menten(substrate, km)
                * ph_factor * thermal_factor * damage_factor * redox_gate * cofactor_gate
            flux = math.min(substrate, math.max(0, flux))
            if reaction.co_substrate then
                local stoich = reaction.co_substrate_stoich or 1
                flux = math.min(flux, co_substrate / stoich)
            end
            if reaction.cofactor_cost then
                flux = math.min(flux, (cell.coa or 0) / reaction.cofactor_cost)
            end

            if flux > 0 then
                pools[reaction.substrate] = substrate - flux
                if reaction.co_substrate then
                    local stoich = reaction.co_substrate_stoich or 1
                    pools[reaction.co_substrate] = math.max(0, co_substrate - flux * stoich)
                end
                pools[reaction.product] = clamp_fn((pools[reaction.product] or 0) + flux, 0, 14)
                total_atp += flux * (reaction.atp or 0)
                total_nadh += flux * (reaction.nadh or 0)
                total_fadh2 += flux * (reaction.fadh2 or 0)
                total_gtp += flux * (reaction.gtp or 0)
                if reaction.nadph then cell.nadph = clamp_fn(cell.nadph + flux * reaction.nadph, 0, 2.5) end
                if reaction.fadh2 then cell.fad = math.max(0, cell.fad - flux * reaction.fadh2) end
                if reaction.coa_delta then cell.coa = clamp_fn(cell.coa + flux * reaction.coa_delta, 0, 2) end
                total_flux += flux
                fluxes[reaction.name] = (fluxes[reaction.name] or 0) + flux

                if reaction.product == "ammonium" then
                    local assimilated = flux * 0.62
                    cell.stores.N = clamp_fn(cell.stores.N + assimilated, 0, 5)
                    pools.ammonium = math.max(0, pools.ammonium - assimilated)
                elseif reaction.trait == "amino_acid_catabolism" then
                    cell.stores.N = clamp_fn(cell.stores.N + flux * 0.42, 0, 5)
                end
            end
        end
    end

    cell.reaction_total = total_flux
    return total_atp, total_nadh, total_fadh2, total_gtp
end

return ReactionEngine
