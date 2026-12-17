--!strict
-- Spatial hash for cell lookup, viewport queries, and short-range ecology.
-- Cells occupy exactly one bucket; movement updates are O(1) amortized.
local SpatialHash = {}
SpatialHash.__index = SpatialHash

function SpatialHash.new(bucket_size)
    local self = {
        bucket_size = bucket_size or 192,
        buckets = {},
        count = 0,
        queries = 0,
        candidates_last = 0,
    }
    return setmetatable(self, SpatialHash)
end

local function bucket_key(self, x, y)
    local bx = math.floor(x / self.bucket_size)
    local by = math.floor(y / self.bucket_size)
    -- World coordinates are non-negative and under 65,536 buckets wide.
    return by * 65536 + bx
end

function SpatialHash:clear()
    table.clear(self.buckets)
    self.count = 0
    self.queries = 0
    self.candidates_last = 0
end

function SpatialHash:insert(cell)
    if cell._spatial_key ~= nil then
        self:remove(cell)
    end
    local key = bucket_key(self, cell.x, cell.y)
    local bucket = self.buckets[key]
    if bucket == nil then
        bucket = {}
        self.buckets[key] = bucket
    end
    local slot = #bucket + 1
    bucket[slot] = cell
    cell._spatial_key = key
    cell._spatial_slot = slot
    self.count += 1
end

function SpatialHash:remove(cell)
    local key = cell._spatial_key
    if key == nil then return end
    local bucket = self.buckets[key]
    local slot = cell._spatial_slot
    if bucket and slot and bucket[slot] == cell then
        local last_index = #bucket
        local last = bucket[last_index]
        bucket[slot] = last
        bucket[last_index] = nil
        if last and last ~= cell then last._spatial_slot = slot end
        if #bucket == 0 then self.buckets[key] = nil end
        self.count = math.max(0, self.count - 1)
    end
    cell._spatial_key = nil
    cell._spatial_slot = nil
end

function SpatialHash:update(cell)
    local key = bucket_key(self, cell.x, cell.y)
    if cell._spatial_key == key then return end
    self:remove(cell)
    local bucket = self.buckets[key]
    if bucket == nil then
        bucket = {}
        self.buckets[key] = bucket
    end
    local slot = #bucket + 1
    bucket[slot] = cell
    cell._spatial_key = key
    cell._spatial_slot = slot
    self.count += 1
end

function SpatialHash:rebuild(cells)
    self:clear()
    for _, cell in cells do self:insert(cell) end
end

-- Broadphase query. Results are written into a caller-owned array to avoid
-- allocating a new candidate list every frame.
function SpatialHash:query_aabb_into(x1, y1, x2, y2, out)
    table.clear(out)
    local size = self.bucket_size
    local min_x, max_x = math.floor(x1 / size), math.floor(x2 / size)
    local min_y, max_y = math.floor(y1 / size), math.floor(y2 / size)
    local visited = 0
    for by = min_y, max_y do
        local row = by * 65536
        for bx = min_x, max_x do
            local bucket = self.buckets[row + bx]
            if bucket then
                for i = 1, #bucket do
                    out[#out + 1] = bucket[i]
                    visited += 1
                end
            end
        end
    end
    self.queries += 1
    self.candidates_last = visited
    return out
end

function SpatialHash:query_radius_into(x, y, radius, out)
    return self:query_aabb_into(x - radius, y - radius, x + radius, y + radius, out)
end

return SpatialHash
