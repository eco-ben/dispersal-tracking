using NCDatasets, Dates

ds  = NCDataset("C:/Users/grier/Downloads/ofes_surface_uv.nc")

lon = Float64.(ds["lon"][:]);  lat = Float64.(ds["lat"][:])   # must be increasing
@assert issorted(lat)

tvec = ds["time"][:]

k = 1                                                          # depth level
ocean = map(x -> !(ismissing(x) || isnan(x)), ds["u"][:, :, k, 1])

u = Float64.(coalesce.(ds["u"][:,:,k,:] ./ 100, 0.0))                 # check dim order!
v = Float64.(coalesce.(ds["v"][:,:,k,:] ./ 100, 0.0))

replace!(u, NaN=>0.0); replace!(v, NaN=>0.0)                   # land -> 0

R = 6.371e6
dlon, dlat = lon[2]-lon[1], lat[2]-lat[1]
dx = reshape(R*deg2rad(dlon) .* cosd.(lat), 1, :, 1)           # m per cell (varies with lat)
dy = R*deg2rad(dlat)
ug, vg = u ./ dx, v ./ dy                                      # now in 1/s
