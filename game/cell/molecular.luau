--!strict
-- Deterministic schematic molecular layout for a selected prokaryotic cell.
-- Geometry is generated once per genome signature, then animated from live state.
local Molecular = {}

local function unit(seed, index, salt)
    local n = math.sin(seed * 12.9898 + index * 78.233 + salt * 37.719) * 43758.5453123
    return n - math.floor(n)
end

local function signature(cell)
    return tostring(#cell.genes) .. ":" .. tostring(#(cell.dna or "")) .. ":"
        .. tostring(cell.genome_revision or 0) .. ":" .. tostring(cell.plasmid_count or 0)
end

local function inside_region(x, y, rx, ry)
    return (x / rx) ^ 2 + (y / ry) ^ 2 < 1
end

function Molecular.ensure(cell)
    local stamp = signature(cell)
    if cell.molecular and cell.molecular.signature == stamp then return cell.molecular end

    local seed = (cell.id or 1) * 101
    local data = {
        signature = stamp,
        dna = {},
        ribosomes = {},
        transcripts = {},
        protein_sites = {},
        membrane_sites = {},
        granules = {},
        metabolite_sites = {},
    }

    -- Stable double-helix coordinates. The displayed helix is a compact nucleoid
    -- motif rather than a literal scale model of the entire chromosome.
    for i = 1, 144 do
        local t = (i - 1) / 143
        data.dna[i] = { t = t, x = -0.52 + t * 1.04, phase = t * math.pi * 13 }
    end

    -- Uniformly distributed cytoplasmic sites, rejecting the nucleoid volume.
    for i = 1, 112 do
        local x = (unit(seed, i, 1) * 2 - 1) * 0.78
        local y = (unit(seed, i, 2) * 2 - 1) * 0.70
        if inside_region(x, y, 0.34, 0.20) then
            x = if x < 0 then x - 0.30 else x + 0.30
        end
        data.ribosomes[i] = { x = x, y = y, phase = unit(seed, i, 3) * math.pi * 2 }
    end

    for i = 1, 44 do
        local angle = unit(seed, i, 4) * math.pi * 2
        data.transcripts[i] = { angle = angle, length = 0.22 + unit(seed, i, 5) * 0.34, bend = unit(seed, i, 6) * 0.18 }
    end

    local protein_count = math.min(64, #cell.genes)
    for i = 1, protein_count do
        local gene = cell.genes[i]
        local profile = gene.protein
        local membrane = profile and (profile.hydrophobic or 0) > 0.53
        local angle = unit(seed, i, 7) * math.pi * 2
        local radius = 0.22 + unit(seed, i, 8) * 0.46
        data.protein_sites[i] = {
            gene_index = i,
            x = math.cos(angle) * radius,
            y = math.sin(angle) * radius * 0.72,
            angle = angle,
            membrane = membrane,
            phase = unit(seed, i, 9) * math.pi * 2,
        }
    end

    local membrane_count = math.clamp(math.floor(5 + ((cell.traits and cell.traits.transport) or 0) * 5), 5, 28)
    for i = 1, membrane_count do
        data.membrane_sites[i] = { angle = (i / membrane_count) * math.pi * 2, phase = unit(seed, i, 10) }
    end

    for i = 1, 16 do
        local angle = unit(seed, i, 11) * math.pi * 2
        data.granules[i] = { angle = angle, radius = 0.38 + unit(seed, i, 12) * 0.30, size = 0.018 + unit(seed, i, 13) * 0.024 }
    end

    for i = 1, 64 do
        local angle = unit(seed, i, 14) * math.pi * 2
        local radius = 0.16 + unit(seed, i, 15) * 0.57
        data.metabolite_sites[i] = { x = math.cos(angle) * radius, y = math.sin(angle) * radius * 0.68, phase = unit(seed, i, 16) * math.pi * 2 }
    end

    cell.molecular = data
    return data
end

local function draw_helix(cell, data, cx, cy, r, phase)
    local previous_a_x, previous_a_y, previous_b_x, previous_b_y
    local points = data.dna
    local count = #points
    for i = 1, count do
        local point = points[i]
        local px = cx + point.x * r * 0.72
        local wave = math.sin(point.phase + phase * 0.18) * r * 0.105
        local py_a = cy - r * 0.16 + wave
        local py_b = cy - r * 0.16 - wave
        if previous_a_x then
            gfx.line(previous_a_x, previous_a_y, px, py_a, math.max(1, r * 0.007), 0x6de2d0ff)
            gfx.line(previous_b_x, previous_b_y, px, py_b, math.max(1, r * 0.007), 0xf1c77aff)
        end
        if i % 5 == 1 then gfx.line(px, py_a, px, py_b, math.max(1, r * 0.004), 0xb9d6e0bb) end
        previous_a_x, previous_a_y = px, py_a
        previous_b_x, previous_b_y = px, py_b
    end
end

function Molecular.draw_inside(cell, cx, cy, r)
    local data = Molecular.ensure(cell)
    local phase = (cell.expression_phase or 0) + (cell.age or 0) * 0.13
    local dna_w, dna_h = r * 0.78, r * 0.36

    -- Nucleoid volume and chromosomal DNA.
    gfx.rrect(cx - dna_w * 0.62, cy - r * 0.40, dna_w * 1.24, r * 0.50, math.max(8, r * 0.055), 0x124d62a0)
    draw_helix(cell, data, cx, cy, r, phase)

    -- Replication forks appear only while the chromosome is being copied.
    local replication = cell.replication_progress or 0
    if replication > 0.08 then
        local fork_x = cx + (replication - 0.5) * dna_w * 0.82
        gfx.ring(fork_x, cy - r * 0.16, math.max(4, r * 0.035), math.max(1, r * 0.006), 0xffe6a0ff)
        gfx.ring(2 * cx - fork_x, cy - r * 0.16, math.max(3, r * 0.025), math.max(1, r * 0.005), 0xffe6a077)
    end

    -- Plasmid circles are spatially separate from the nucleoid.
    local plasmids = math.min(6, cell.plasmid_count or 0)
    for i = 1, plasmids do
        local angle = i * 2.399 + phase * 0.05
        local px = cx + math.cos(angle) * r * 0.62
        local py = cy + math.sin(angle) * r * 0.48
        gfx.ring(px, py, r * (0.035 + (i % 2) * 0.009), math.max(1, r * 0.006), 0xc6a9ffff)
        gfx.circle(px + r * 0.02, py, math.max(1, r * 0.008), 0xe7dbffff)
    end

    -- Transcripts emerge from the nucleoid; active mRNA abundance controls count.
    local mrna_pool = 0
    for _, gene in cell.genes do mrna_pool += gene.mrna or 0 end
    local transcript_count = math.min(#data.transcripts, math.floor(mrna_pool * 1.9))
    for i = 1, transcript_count do
        local item = data.transcripts[i]
        local a = item.angle + phase * 0.06
        local sx = cx + math.cos(a) * dna_w * 0.27
        local sy = cy - r * 0.15 + math.sin(a) * dna_h * 0.25
        local ex = cx + math.cos(a) * r * item.length
        local ey = cy + math.sin(a) * r * item.length * 0.76
        local mx = (sx + ex) * 0.5 + math.sin(a + phase) * r * item.bend
        local my = (sy + ey) * 0.5 - math.cos(a + phase) * r * item.bend
        gfx.line(sx, sy, mx, my, math.max(1, r * 0.005), 0x8de4c8dd)
        gfx.line(mx, my, ex, ey, math.max(1, r * 0.005), 0x8de4c8dd)
    end

    -- Ribosomes are drawn from a stable distribution. Translation-active particles
    -- pulse according to live mRNA and protein synthesis capacity.
    local ribosome_count = math.clamp(math.floor(28 + (cell.ribosome_capacity or 0.8) * 42), 20, #data.ribosomes)
    local translation_level = math.clamp(((cell.traits and cell.traits.translation) or 0) / 2.5, 0, 1)
    for i = 1, ribosome_count do
        local item = data.ribosomes[i]
        local pulse = 0.85 + math.sin(phase * 1.7 + item.phase) * 0.12 * translation_level
        local px, py = cx + item.x * r, cy + item.y * r
        local size = math.max(1.6, r * 0.012) * pulse
        gfx.circle(px, py, size, 0xe4c88cff)
        gfx.circle(px + size * 0.28, py - size * 0.24, size * 0.48, 0xffefc0ff)
    end

    -- Proteins are positioned according to their sequence-derived hydrophobicity.
    for i, item in data.protein_sites do
        local gene = cell.genes[item.gene_index]
        if gene then
            local amount = math.clamp(gene.protein_amount or 0, 0, 2.4)
            if amount > 0.12 then
                local px, py
                if item.membrane then
                    local a = item.angle + math.sin(phase + item.phase) * 0.05
                    px, py = cx + math.cos(a) * r * 0.79, cy + math.sin(a) * r * 0.67
                else
                    px, py = cx + item.x * r, cy + item.y * r
                end
                local confidence = gene.protein and gene.protein.function_confidence or 0
                local hue = (i * 0.071 + confidence * 0.18) % 1
                local pr = math.max(1.6, 2.0 + amount * 1.45)
                gfx.circle(px, py, pr, gfx.hsv(hue, 0.68, 0.95, 0.95))
                if confidence > 0.60 then gfx.ring(px, py, pr + 1.2, 0.8, 0xd6f1e9aa) end
            end
        end
    end

    -- Transport and secretion complexes distributed along the envelope.
    for i, item in data.membrane_sites do
        local a = item.angle + math.sin(phase * 0.4 + item.phase) * 0.012
        local px, py = cx + math.cos(a) * r * 0.91, cy + math.sin(a) * r * 0.74
        local color = if i % 3 == 0 then 0xffd08cff else if i % 3 == 1 then 0x8ce6d4ff else 0xb6c9f5ff
        gfx.rrect(px - 2.5, py - 6, 5, 12, 2, color)
        gfx.circle(px, py, 1.3, 0xf5f7eaff)
    end

    -- Storage granules scale with carbohydrate, polyphosphate and lipid reserves.
    local store = cell.stores or {}
    local reserve = math.clamp((store.C or 0) / 12 + (store.P or 0) / 2 + (store.lipid or 0) / 2, 0.12, 1.7)
    local granule_count = math.clamp(math.floor(2 + reserve * 6), 2, #data.granules)
    for i = 1, granule_count do
        local item = data.granules[i]
        local a = item.angle + phase * 0.025
        local radius = item.radius * r
        local px, py = cx + math.cos(a) * radius, cy + math.sin(a) * radius * 0.62
        local size = r * item.size * math.clamp(reserve, 0.45, 1.35)
        gfx.circle(px, py, math.max(2, size), i % 2 == 0 and 0xd8b879e8 or 0x80b8c8e8)
        gfx.ring(px, py, math.max(2.5, size + 1), 0.8, 0xece0b477)
    end

    -- Food vacuoles represent internalized prey biomass being digested.
    local vacuoles = cell.food_vacuoles or {}
    local vacuole_count = math.min(8, #vacuoles)
    for i = 1, vacuole_count do
        local angle = i * 2.399 + phase * 0.025
        local px = cx + math.cos(angle) * r * (0.43 + (i % 2) * 0.08)
        local py = cy + math.sin(angle) * r * 0.34
        local digestion_level = math.clamp(vacuoles[i].remaining or 0.5, 0.1, 1.8)
        local vr = r * (0.045 + digestion_level * 0.018)
        gfx.circle(px, py, vr, 0x9d714fdd)
        gfx.ring(px, py, vr + math.max(1.5, r * 0.008), math.max(1, r * 0.007), 0xe9b879ee)
        gfx.circle(px - vr * 0.22, py - vr * 0.18, math.max(1.2, vr * 0.20), 0xffdba0dd)
    end

    -- Metabolite cloud: abundance influences particle count, not atom counts.
    local metabolite_total = 0
    for _, value in cell.metabolites do metabolite_total += value end
    local metabolite_count = math.clamp(math.floor(8 + math.sqrt(math.max(0, metabolite_total)) * 2.2), 8, #data.metabolite_sites)
    for i = 1, metabolite_count do
        local item = data.metabolite_sites[i]
        local wobble = 1 + math.sin(phase + i) * 0.025
        local px, py = cx + item.x * r * wobble, cy + item.y * r * wobble
        local color = if i % 5 == 0 then 0xffc88cff else if i % 5 == 1 then 0x93c9efff else if i % 5 == 2 then 0xf0d58cff else if i % 5 == 3 then 0x9be0bdff else 0xb8c6d9cc
        gfx.circle(px, py, math.max(1.1, r * 0.006), color)
    end

    -- Division scaffold becomes a visible ring when septum assembly is underway.
    local septum = cell.septum_progress or 0
    if septum > 0.10 then
        local ring_r = r * (0.18 + septum * 0.44)
        gfx.ring(cx, cy, ring_r, math.max(1, r * 0.009), 0xffc98aff)
    end
end

return Molecular
