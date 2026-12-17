using CSV, DataFrames
data_dir = "C:/Users/grier/Documents/Projects/gridded_kerg_data/"

cd(data_dir)
if (!isdir("OFES_monthly"))
    mkdir("OFES_monthly")
end

domain_cells = CSV.read("r_internal_data/kerguelen_cells.csv", DataFrame)
min_lon, max_lon = extrema(domain_cells.lon)
min_lat, max_lat = extrema(domain_cells.lat)

ofes_lon = 0.1:0.1:360.0
ofes_lat = -75.9:0.1:76

