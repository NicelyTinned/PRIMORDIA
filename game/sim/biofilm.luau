--!strict
-- Extracellular polymeric substance (EPS) proxy and local cell adhesion.
local Biofilm = {}

function Biofilm.update(cell, world, field_index, dt)
    local matrix = world.fields[38]
    if not matrix then return 0 end
    local traits = cell.traits or {}
    local synthesis = (traits.biofilm_matrix or 0) * 0.050 + (traits.adhesion or 0) * 0.018
    local amount = synthesis * dt
    matrix[field_index] = math.clamp(matrix[field_index] + amount, 0, 100)
    cell.matrix_coat = math.clamp((cell.matrix_coat or 0) + amount * 0.45 - dt * 0.0008, 0, 1.5)
    local local_matrix = matrix[field_index]
    cell.surface_drag = math.clamp(local_matrix * 0.004 + cell.matrix_coat * 0.34, 0, 0.72)
    return cell.surface_drag
end

function Biofilm.apply_adhesion(cell, cell_grid, dt, candidates)
    local adhesion = (cell.traits and cell.traits.adhesion) or 0
    if adhesion < 0.18 then return end
    cell_grid:query_radius_into(cell.x, cell.y, 58, candidates)
    local ax, ay, weight = 0, 0, 0
    for _, other in candidates do
        if other ~= cell and other.alive ~= false and not other.consumed then
            local dx, dy = other.x - cell.x, other.y - cell.y
            local d2 = dx * dx + dy * dy
            if d2 > 1 and d2 < 58 * 58 then
                local neighbor_adhesion = (other.traits and other.traits.adhesion) or 0
                local matrix_factor = math.clamp(((cell.matrix_coat or 0) + (other.matrix_coat or 0)) * 0.35 + neighbor_adhesion * 0.25, 0, 1)
                local w = matrix_factor / math.sqrt(d2)
                ax += dx * w
                ay += dy * w
                weight += w
            end
        end
    end
    if weight > 0 then
        local force = math.clamp(adhesion * 0.16, 0, 0.42)
        cell.vx += ax / weight * force * dt
        cell.vy += ay / weight * force * dt
    end
end

return Biofilm
