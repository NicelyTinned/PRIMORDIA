--!strict
-- Gene-gated phagotrophy: membrane capture, internalization and gradual digestion.
-- This is a deliberately simplified predatory-protist strategy in a microbial sandbox.
local Predation = {}
local Organelles = require("cell/organelles")

local function radius(cell)
    local base = 6.2 + math.sqrt(math.max(0.1, cell.biomass or 1)) * 3.1
    return math.clamp(base * (cell.size_scale or 1), 7, 28)
end

local function alive(cell)
    return cell and cell.alive ~= false and not cell.consumed and (cell.health or 0) > 0
end

function Predation.digest(cell, dt)
    local vacuoles = cell.food_vacuoles
    if not vacuoles or #vacuoles == 0 then return 0 end
    local digestion = (cell.traits and cell.traits.lysosomal_digestion) or 0
    local maturation_trait = (cell.traits and cell.traits.phagosome_maturation) or 0
    local organelles = Organelles.initialize(cell)
    local lysosome = organelles.lysosomes
    lysosome.lumen_pH += (5.0 - lysosome.lumen_pH) * math.clamp(dt * (0.008 + maturation_trait * 0.012), 0, 0.22)
    local total = 0
    for i = #vacuoles, 1, -1 do
        local vacuole = vacuoles[i]
        vacuole.maturation = math.clamp((vacuole.maturation or 0) + dt * (0.012 + maturation_trait * 0.035), 0, 1)
        vacuole.pH = (vacuole.pH or 6.8) + (lysosome.lumen_pH - (vacuole.pH or 6.8)) * math.clamp(dt * 0.018, 0, 0.25)
        local acid_activity = math.exp(-((vacuole.pH - 5.1) / 1.8) ^ 2)
        local lysosome_capacity = organelles.lysosome_capacity or 0.4
        local rate = dt * (0.004 + digestion * 0.070 + lysosome_capacity * 0.018)
            * (0.18 + vacuole.maturation * 0.82) * (0.25 + acid_activity * 0.75)
        local amount = math.min(vacuole.remaining, rate)
        if amount > 0 then
            vacuole.remaining -= amount
            total += amount
            cell.stores.C = math.min(20, cell.stores.C + amount * vacuole.carbon)
            cell.stores.N = math.min(8, cell.stores.N + amount * vacuole.nitrogen)
            cell.stores.P = math.min(5, cell.stores.P + amount * vacuole.phosphorus)
            cell.stores.S = math.min(4, cell.stores.S + amount * vacuole.sulfur)
            cell.stores.amino = math.min(8, cell.stores.amino + amount * 0.24)
            cell.stores.lipid = math.min(6, cell.stores.lipid + amount * 0.11)
            cell.energy = math.min(150, cell.energy + amount * 5.8)
            cell.biomass = math.min(2.4, cell.biomass + amount * 0.035)
        end
        if vacuole.remaining <= 0.001 then
            table.remove(vacuoles, i)
        end
    end
    cell.digestion_flux = total / math.max(dt, 0.0001)
    return total
end

function Predation.update(world, cell_grid, dt, candidates)
    local cells = world.cells
    -- Clear dangling capture links when either participant died or an action was
    -- interrupted by another event (e.g. starvation during a long engulfment).
    for i, cell in cells do
        local owner = cell.being_engulfed_by
        if owner and (not alive(owner) or not owner.engulfing or owner.engulfing.prey ~= cell) then
            cell.being_engulfed_by = nil
            if alive(cell) then cell_grid:update(cell) end
        end
        if i % 64 == 0 then coroutine.yield() end
    end
    for i, predator in cells do
        if alive(predator) and not predator.being_engulfed_by then
            predator.predation_cooldown = math.max(0, (predator.predation_cooldown or 0) - dt)
            local traits = predator.traits or {}
            local phago = traits.phagocytosis or 0
            local remodel = traits.membrane_remodeling or 0
            local digestive = traits.lysosomal_digestion or 0
            if predator.engulfing then
                local action = predator.engulfing
                local prey = action.prey
                if not alive(prey) then
                    if prey then prey.being_engulfed_by = nil end
                    predator.engulfing = nil
                else
                    local prey_traits = prey.traits or {}
                    local escape_drive = math.clamp((prey_traits.motility or 0) * 0.025
                        + (prey_traits.membrane or 0) * 0.012 + (prey_traits.membrane_remodeling or 0) * 0.018, 0, 0.12)
                    local escape_chance = dt * escape_drive * (1 - action.progress * 0.8)
                    if action.progress < 0.88 and math.random() < escape_chance then
                        prey.being_engulfed_by = nil
                        prey.vx = math.cos(action.angle) * (3 + (prey_traits.motility or 0) * 5)
                        prey.vy = math.sin(action.angle) * (3 + (prey_traits.motility or 0) * 5)
                        cell_grid:update(prey)
                        predator.engulfing = nil
                        predator.predation_cooldown = 1.2
                    else
                        action.progress = math.clamp(action.progress + dt * (0.075 + phago * 0.035 + remodel * 0.055), 0, 1)
                        predator.energy = math.max(0, predator.energy - dt * (0.025 + remodel * 0.045))
                        local r = radius(predator)
                        local distance = r * (1.10 - action.progress * 0.72)
                        prey.x = predator.x + math.cos(action.angle) * distance
                        prey.y = predator.y + math.sin(action.angle) * distance * 0.82
                        prey.vx, prey.vy = predator.vx * 0.4, predator.vy * 0.4
                        prey.being_engulfed_by = predator
                        cell_grid:update(prey)
                        if action.progress >= 1 and #(predator.food_vacuoles or {}) < 8 then
                            -- A rare compatible prey cell can survive engulfment as an
                            -- endosymbiont rather than being sent to digestion.
                            local established_symbiosis = Organelles.try_capture(predator, prey)
                            prey.consumed = true
                            prey.health = 0
                            prey.alive = false
                            cell_grid:remove(prey)
                            if not established_symbiosis then
                                predator.food_vacuoles = predator.food_vacuoles or {}
                                local stores = prey.stores or {}
                                predator.food_vacuoles[#predator.food_vacuoles + 1] = {
                                    remaining = math.max(0.35, (prey.biomass or 1) * 0.72 + (stores.C or 0) * 0.045),
                                    carbon = 0.52 + math.min(0.35, (stores.C or 0) * 0.025),
                                    nitrogen = 0.18 + math.min(0.14, (stores.N or 0) * 0.045),
                                    phosphorus = 0.055 + math.min(0.05, (stores.P or 0) * 0.035),
                                    sulfur = 0.025 + math.min(0.02, (stores.S or 0) * 0.025),
                                }
                            else
                                world.total_endosymbioses = (world.total_endosymbioses or 0) + 1
                            end
                            predator.engulfing = nil
                            predator.predation_cooldown = 3.5
                            world.total_predations = (world.total_predations or 0) + 1
                            world.total_deaths = (world.total_deaths or 0) + 1
                        elseif action.progress >= 1 then
                            -- The vacuole budget is full; release the prey instead.
                            prey.being_engulfed_by = nil
                            predator.engulfing = nil
                            predator.predation_cooldown = 2.0
                        end
                    end
                end
            elseif phago > 0.18 and remodel > 0.16 and digestive > 0.14
                and predator.predation_cooldown <= 0
                and #(predator.food_vacuoles or {}) < 8
                and math.random() < dt * (0.025 + phago * 0.055) then
                local pr = radius(predator)
                local search_radius = pr * 2.25
                cell_grid:query_radius_into(predator.x, predator.y, search_radius, candidates)
                local best, best_d2 = nil, search_radius * search_radius
                for _, prey in candidates do
                    if prey ~= predator and alive(prey) and not prey.being_engulfed_by
                        and prey.species_id ~= predator.species_id then
                        local prey_r = radius(prey)
                        local d2 = (predator.x - prey.x) ^ 2 + (predator.y - prey.y) ^ 2
                        local size_ok = prey_r <= pr * 0.88 and pr >= prey_r * 1.12
                        local contact_ok = d2 <= (pr + prey_r + 5) ^ 2
                        if size_ok and contact_ok and d2 < best_d2 then
                            best, best_d2 = prey, d2
                        end
                    end
                end
                if best then
                    local angle = math.atan(best.y - predator.y, best.x - predator.x)
                    predator.engulfing = { prey = best, progress = 0, angle = angle }
                    best.being_engulfed_by = predator
                    predator.membrane_state = nil
                end
            end
        end
        if i % 64 == 0 then coroutine.yield() end
    end
end

return Predation
