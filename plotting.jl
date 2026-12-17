using GLMakie, Dates

function field_at(t, secs, speed)
    m = clamp(searchsortedlast(secs, t), 1, length(secs)-1)
    w = (t - secs[m]) / (secs[m+1] - secs[m])
    @views (1-w) .* speed[:,:,m] .+ w .* speed[:,:,m+1]
end

function particle_tracking_animation(df, ocean, u, v, secs, filename; t_col=:t, ID_col=:ID, lon_col=:lon, lat_col=:lat)

    times = sort(unique(df[:, t_col]))
    nt = length(times)
    n_parts = maximum(df[:, ID_col])

    lonm = fill(NaN, nt, n_parts)
    latm = fill(NaN, nt, n_parts)

    for row in eachrow(Matrix(df[:, [ID_col, t_col, lon_col, lat_col]]))
        ti = searchsortedfirst(times, row[2])
        lonm[ti, Int(row[1])] = row[3]
        latm[ti, Int(row[1])] = row[4]
    end

    # background: speed (m/s), land = NaN, linearly blended between monthly snapshots
    speed = ifelse.(ocean, sqrt.(u.^2 .+ v.^2), NaN)

    i     = Observable(1)
    bg    = @lift(field_at(times[$i], secs, speed))
    px    = @lift(lonm[$i, :]);  py = @lift(latm[$i, :])
    tail  = @lift begin
        pts = Point2f[]
        for p in 1:n_parts
            append!(pts, Point2f.(lonm[max(1,$i-7):$i, p], latm[max(1,$i-7):$i, p]))
            push!(pts, Point2f(NaN, NaN))             # break the line between particles
        end
        pts
    end

    title = @lift("day $(round(Int,(times[$i]-times[1])/86400)) — " *
                string(Date(tvec[1] + Second(round(Int, times[$i])))))

    fig = Figure(size=(800, 700))
    ax  = Axis(fig[1,1]; title=title, xlabel="lon", ylabel="lat")
    hm  = heatmap!(ax, lon, lat, bg; colormap=:deep, colorrange=(0, 1.0), nan_color=:lightgray)
    lines!(ax, tail; color=(:white, 0.5), linewidth=1)
    scatter!(ax, px, py; color=:red, markersize=4)
    Colorbar(fig[1,2], hm; label="surface speed (m/s)")

    record(fig, filename, 1:nt; framerate=10) do k
        i[] = k
    end

    return nothing

end