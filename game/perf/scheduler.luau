--!strict
-- Cooperative coroutine scheduler. This is time-slicing, not multithreading.
local Scheduler = {}
Scheduler.__index = Scheduler

function Scheduler.new(default_budget)
    return setmetatable({
        active = nil,
        default_budget = default_budget or 8,
        last_resumes = 0,
        total_resumes = 0,
        completed_jobs = 0,
        failed_jobs = 0,
        last_error = nil,
    }, Scheduler)
end

function Scheduler:start(callback)
    if self.active ~= nil then return false end
    self.last_error = nil
    self.active = coroutine.create(callback)
    return true
end

function Scheduler:cancel()
    self.active = nil
    self.last_resumes = 0
end

function Scheduler:is_busy()
    return self.active ~= nil
end

-- Resumes at most `budget` slices. The caller controls the frame budget based
-- on population size/device tier to avoid long unbounded update frames.
function Scheduler:pump(budget)
    local limit = math.max(1, budget or self.default_budget)
    local resumed = 0
    while self.active ~= nil and resumed < limit do
        local ok, err = coroutine.resume(self.active)
        resumed += 1
        self.total_resumes += 1
        if not ok then
            self.last_error = tostring(err)
            self.active = nil
            self.failed_jobs += 1
            break
        end
        if coroutine.status(self.active) == "dead" then
            self.active = nil
            self.completed_jobs += 1
            break
        end
    end
    self.last_resumes = resumed
    return self.last_error, resumed
end

return Scheduler
