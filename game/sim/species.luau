--!strict
-- Phenotype/genome-cluster species registry. Species are practical simulation
-- clusters, not formal taxonomic descriptions or a phylogenetic species concept.
local Species = {}
Species.__index = Species

local GENERA = { "Aster", "Cyano", "Vita", "Luma", "Thermo", "Pelago", "Nitra", "Sulfuro", "Metha", "Glacio", "Ferru", "Cocco", "Bacillo", "Marina", "Vesica", "Aero", "Rhizo", "Nocti", "Proto", "Halio" }
local EPITHETS = { "minor", "vorax", "lucens", "motilis", "tenuis", "robusta", "ferox", "calida", "frigida", "lenta", "rapida", "profunda", "limnetica", "sulfata", "oxydans", "glucophila", "nitrata", "pelagica", "compacta", "flexilis" }

function Species.new(families)
    return setmetatable({
        families = families,
        list = {},
        by_id = {},
        next_id = 1,
        active_count = 0,
        total_assignments = 0,
        ranked_cache = {},
        dirty = true,
        threshold = 0.79,
    }, Species)
end

local function genome_profile(cell, families)
    local profile = table.create(#families, 0)
    for i, family in families do
        local best = 0
        for _, gene in cell.genes do
            local score = gene.protein and gene.protein.function_scores[family.trait] or 0
            if score > best then best = score end
        end
        profile[i] = best
    end
    return profile
end

local function similarity(a, b)
    local dot, aa, bb = 0, 0, 0
    local active_a, active_b, shared = 0, 0, 0
    for i = 1, #a do
        local av, bv = a[i] or 0, b[i] or 0
        dot += av * bv
        aa += av * av
        bb += bv * bv
        local ap, bp = av > 0.24, bv > 0.24
        if ap then active_a += 1 end
        if bp then active_b += 1 end
        if ap and bp then shared += 1 end
    end
    local cosine = dot / (math.sqrt(aa * bb) + 0.0001)
    local jaccard = shared / math.max(1, active_a + active_b - shared)
    return cosine * 0.58 + jaccard * 0.42
end

local function species_name(id)
    local genus = GENERA[((id - 1) % #GENERA) + 1]
    local epithet = EPITHETS[(math.floor((id - 1) / #GENERA) + id * 7 - 1) % #EPITHETS + 1]
    return genus .. " " .. epithet
end

function Species:register(cell)
    local profile = genome_profile(cell, self.families)
    local best, best_score = nil, -1
    for _, candidate in self.list do
        local score = similarity(profile, candidate.profile)
        if score > best_score then best, best_score = candidate, score end
    end
    if best and best_score >= self.threshold then
        if best.population == 0 then
            best.extinct = false
            self.active_count += 1
        end
        best.population += 1
        best.total_births += 1
        best.last_similarity = best_score
        cell.species_id = best.id
        cell.species_similarity = best_score
    else
        local id = self.next_id
        self.next_id += 1
        local record = {
            id = id,
            name = species_name(id),
            population = 1,
            total_births = 1,
            origin_generation = cell.generation or 0,
            founder_id = cell.id,
            parent_species_id = cell.parent_species_id,
            profile = profile,
            last_similarity = 1,
            extinct = false,
        }
        self.list[#self.list + 1] = record
        self.by_id[id] = record
        self.active_count += 1
        cell.species_id = id
        cell.species_similarity = 1
    end
    self.total_assignments += 1
    self.dirty = true
    return self.by_id[cell.species_id], best == nil or best_score < self.threshold
end

function Species:unregister(cell)
    local record = self.by_id[cell.species_id]
    if not record then return end
    record.population = math.max(0, record.population - 1)
    if record.population == 0 and not record.extinct then
        record.extinct = true
        self.active_count = math.max(0, self.active_count - 1)
    end
    self.dirty = true
end

function Species:reclassify(cell)
    self:unregister(cell)
    cell.species_id = nil
    return self:register(cell)
end

function Species:get(id)
    return self.by_id[id]
end

function Species:ranked_into(out, include_extinct)
    -- Rebuild the ranking only after a population/genotype change, not every render.
    if self.dirty then
        table.clear(self.ranked_cache)
        for _, record in self.list do
            self.ranked_cache[#self.ranked_cache + 1] = record
        end
        table.sort(self.ranked_cache, function(a, b)
            if a.population == b.population then return a.id < b.id end
            return a.population > b.population
        end)
        self.dirty = false
    end
    table.clear(out)
    for _, record in self.ranked_cache do
        if include_extinct or record.population > 0 then
            out[#out + 1] = record
        end
    end
    return out
end

function Species:clear()
    table.clear(self.list)
    table.clear(self.by_id)
    table.clear(self.ranked_cache)
    self.next_id = 1
    self.active_count = 0
    self.total_assignments = 0
    self.dirty = true
end

return Species
