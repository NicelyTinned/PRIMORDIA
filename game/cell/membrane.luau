--!strict
-- Deformable radial membrane/cortex model used for world rendering and microscopy.
-- This is a 2-D continuum approximation, not a molecular membrane simulation.
local Membrane = {}

local NODE_COUNT = 32
local TAU = math.pi * 2

function Membrane.ensure(cell)
    if cell.membrane_state then return cell.membrane_state end
    local nodes = {}
    for i = 1, NODE_COUNT do
        nodes[i] = {
            angle = (i - 1) / NODE_COUNT * TAU,
            offset = 0,
            velocity = 0,
        }
    end
    cell.membrane_state = {
        nodes = nodes,
        phase = ((cell.id or 1) * 0.61803398875) % TAU,
        tension = 0.72,
        repair = 1,
    }
    return cell.membrane_state
end

local function angle_distance(a, b)
    local d = (a - b + math.pi) % TAU - math.pi
    return d
end

function Membrane.update(cell, dt)
    local state = Membrane.ensure(cell)
    local nodes = state.nodes
    local traits = cell.traits or {}
    local flexibility = math.clamp(0.24 + (traits.membrane_remodeling or 0) * 0.26
        + (traits.adhesion or 0) * 0.08 + (cell.protein_damage or 0) * -0.10, 0.12, 0.82)
    local rest_wave = 0.018 + flexibility * 0.025
    local engulf = cell.engulfing
    local engulf_angle = engulf and engulf.angle or 0
    local engulf_progress = engulf and engulf.progress or 0
    local repair = math.clamp((traits.membrane or 0) * 0.26 + (traits.membrane_remodeling or 0) * 0.30 + 0.30, 0.12, 1.0)
    state.tension = 0.86 - flexibility * 0.48 + (1 - repair) * 0.18
    state.repair = repair
    state.phase += dt * (0.75 + flexibility * 1.5)

    for i = 1, #nodes do
        local node = nodes[i]
        local a = node.angle
        local wave = math.sin(a * 3.0 + state.phase) * rest_wave
            + math.sin(a * 7.0 - state.phase * 0.63) * rest_wave * 0.34
        local target = wave
        if engulf then
            -- Two pseudopod lobes form on either side of the target direction.
            local left = angle_distance(a, engulf_angle - 0.48)
            local right = angle_distance(a, engulf_angle + 0.48)
            local lobe_a = math.exp(-(left * left) / 0.13)
            local lobe_b = math.exp(-(right * right) / 0.13)
            local closure = math.sin(math.clamp(engulf_progress, 0, 1) * math.pi * 0.82)
            target += (lobe_a + lobe_b) * flexibility * 0.58 * closure
        end
        local spring = (target - node.offset) * (5.5 + repair * 6.0)
        local damping = node.velocity * (2.2 + state.tension * 2.0)
        node.velocity += (spring - damping) * dt
        node.offset = math.clamp(node.offset + node.velocity * dt, -0.12, 0.86)
    end
end

local function node_radius(nodes, angle, base_radius)
    local scaled = angle / TAU * #nodes + 1
    local i0 = math.floor(scaled)
    local frac = scaled - i0
    local a = nodes[((i0 - 1) % #nodes) + 1]
    local b = nodes[(i0 % #nodes) + 1]
    return base_radius * (1 + a.offset * (1 - frac) + b.offset * frac)
end

function Membrane.draw_fill(cell, cx, cy, radius, segments, color)
    local state = Membrane.ensure(cell)
    local nodes = state.nodes
    local count = math.max(8, segments or 20)
    -- A thick radial fan approximates a filled deformable contour using only
    -- the engine's line primitive. The segment width overlaps its neighbours.
    for i = 0, count - 1 do
        local angle = (i + 0.5) / count * TAU
        local r = node_radius(nodes, angle, radius)
        local x = cx + math.cos(angle) * r
        local y = cy + math.sin(angle) * r * 0.82
        local width = math.max(1.0, 2 * r * math.sin(math.pi / count) * 1.14)
        gfx.line(cx, cy, x, y, width, color)
    end
end

function Membrane.draw_outline(cell, cx, cy, radius, segments, color, inner_color)
    local state = Membrane.ensure(cell)
    local nodes = state.nodes
    local count = segments or 24
    local outer = color or 0x9cf4dfff
    local inner = inner_color or 0x65bdaeff
    local px, py
    for i = 0, count do
        local a = i / count * TAU
        local r = node_radius(nodes, a, radius)
        local x = cx + math.cos(a) * r
        local y = cy + math.sin(a) * r * 0.82
        if px then
            gfx.line(px, py, x, y, math.max(1.0, radius * 0.045), outer)
            local ir = r * 0.945
            local ix = cx + math.cos(a) * ir
            local iy = cy + math.sin(a) * ir * 0.82
            local prev_a = a - TAU / count
            local prev_r = node_radius(nodes, prev_a, radius) * 0.945
            gfx.line(cx + math.cos(prev_a) * prev_r, cy + math.sin(prev_a) * prev_r * 0.82,
                ix, iy, math.max(0.8, radius * 0.018), inner)
        end
        px, py = x, y
    end
end

function Membrane.radial_scale(cell, angle)
    local state = Membrane.ensure(cell)
    return node_radius(state.nodes, angle, 1)
end

return Membrane
