using Drifters, DataFrames
using OrdinaryDiffEqLowOrderRK            # provides RK4 (add it if needed)
using ProgressMeter

npad = 15                                   # cells; must exceed max daily travel
nx, ny = length(lon), length(lat)
padidx(n) = clamp.((1-npad):(n+npad), 1, n) # replicate edge cells outward
ugp = ug[padidx(nx), padidx(ny), :]
vgp = vg[padidx(nx), padidx(ny), :]

# index coordinates now include the halo offset
lonlat2xy(lo,la) = ((lo-lon[1])/dlon + 0.5 + npad, (la-lat[1])/dlat + 0.5 + npad)
xy2lonlat(x,y)   = (lon[1] + (x-npad-0.5)*dlon,    lat[1] + (y-npad-0.5)*dlat)

secs = [Dates.value(t - tvec[1])/1000 for t in tvec]           # seconds since first snapshot

x0 = [i - 0.5 + npad for i in 1:nx, j in 1:ny][ocean]
y0 = [j - 0.5 + npad for i in 1:nx, j in 1:ny][ocean]

function rk4_60m(prob::ODEProblem; dt=3600.0, safetycopy=false)
    u0 = prob.u0
    prob_func(prob,i,repeat) = remake(prob,u0=u0[i])
    indiv_prob = ODEProblem(prob.f,u0[1],prob.tspan,prob.p)
    ensemble_prob = EnsembleProblem(indiv_prob,prob_func=prob_func,safetycopy=safetycopy)
    solve(ensemble_prob, RK4(), adaptive=false, dt=dt, trajectories=length(u0))
end

function run_cohort(x, y, t_start, ndays; ∫::Function=nothing)
    x, y  = copy(x), copy(y)
    alive = collect(1:length(x))
    recs  = DataFrame[]
    @showprogress for d in 0:ndays-1
        isempty(alive) && break
        ta = t_start + d*86400.0
        m  = searchsortedlast(secs, ta)
        F  = FlowFields(ugp[:,:,m], ugp[:,:,m+1], vgp[:,:,m], vgp[:,:,m+1], [secs[m], secs[m+1]])
        
        I0 = Individuals(F, x[alive], y[alive])
        I = Individuals(I0.📌, I0.🔴, I0.🆔,
                I0.🚄, ∫, I0.🔧,
                I0.P, I0.D, I0.M)

        solve!(I, (ta, ta+86400.0))

        rec = I.🔴
        rec.ID = alive[Int.(rec.ID)]          # Individuals renumbers 1:N each call; restore original IDs
        push!(recs, rec)

        xn = [first(p) for p in I.📌[1, :]]
        yn = [last(p)  for p in I.📌[1, :]]
        x[alive] .= xn;  y[alive] .= yn
        inside = (npad .< xn .< npad+nx) .& (npad .< yn .< npad+ny)
        alive  = alive[inside]                # particles that left the domain stop here
    end
    unique!(vcat(recs...), [:ID, :t])
end

t_release = secs[1]
df = run_cohort(x0, y0, t_release, 60; ∫=rk4_60m)
df.lon = [xy2lonlat(x, y)[1] for (x,y) in zip(df.x, df.y)]
df.lat = [xy2lonlat(x, y)[2] for (x,y) in zip(df.x, df.y)]
df.age_days = (df.t .- t_release) ./ 86400
df.survival = exp.(-0.05 .* df.age_days)      # placeholder mortality; swap in your own

particle_tracking_animation(df, ocean, u, v, secs, "test_1.mp4")