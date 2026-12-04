using Mimi, MimiGIVE, CSVFiles, Query, DataFrames, Random, Statistics, Dates, VegaLite

# Settings
save_list = 
            [
                (:Smoke, :excess_deaths_usa),
                (:Smoke, :temperature)
            ]

pulse_size = 1e-4 # GtC
discount_rates = [(label = "2.0%", prtp = exp(0.001972641) - 1, eta = 1.244458999)]
num_trials = 10_000
emissions_years = [2022, 2025, 2030:10:2100...]
GtC_to_tons_CO2 = 1e9 * 44/12
gas = :CO2

# get fair and rffsp trials (rffsp_fair_sequence comes from constants.jl)
fair_parameter_set_ids = rffsp_fair_sequence[1:num_trials, "fair_id"]
rffsp_sampling_ids     = rffsp_fair_sequence[1:num_trials, "rffsp_id"]

# Variable metadata
variable_list = [
                (compname = :Smoke, varname = :excess_deaths_usa, title = "Excess Deaths in the US per ton CO2", ylabel = "Persons"),
                (compname = :Smoke, varname = :temperature , title = "Temperature Anomaly per ton CO2 (deg C)", ylabel = "degC"),
            ]

for year in emissions_years

    # Directories
    output_dir = joinpath(output_root, "emissions_year_$(year)")
    mkpath(output_dir)

    figure_dir = joinpath(figures_root, "emissions_year_$(year)")
    mkpath(figure_dir)

    # Get model
    m = get_smoke_model(;   smoke_damages_crf = "2part",
                            polynomial = 2,
                            feedback = "dynamic"
                        )

    # Turn off SLR for speed
    update_param!(m, :DamageAggregator, :include_slr, false)

    # Run SC Mortality
    Random.seed!(seed)
    results = 
        compute_smoke_scc(m;
                n                          = num_trials,
                gas                        = gas,
                year                       = year,
                pulse_size                 = pulse_size,
                discount_rates             = discount_rates,
                last_year                  = 2300,
                certainty_equivalent       = false,
                output_dir                 = output_dir,
                save_list                  = save_list,
                save_md                    = false, 
                save_cpc                   = false,
                save_slr_damages           = false,
                compute_sectoral_values    = true,
                compute_domestic_values    = true,
                CIAM_foresight             = :perfect,
                CIAM_GDPcap                = true,
                fair_parameter_set         = :deterministic,         
                fair_parameter_set_ids     = fair_parameter_set_ids, 
                rffsp_sampling             = :deterministic,
                rffsp_sampling_ids         = rffsp_sampling_ids,
        );

    # Compute the marginal impact per ton of CO2
    for var in variable_list

        # Estimate marginal impact
        base = load(joinpath(output_dir, "results", "model_1", "Smoke_$(var.varname).csv")) |> 
            @filter(_.time > 2019) |>
            DataFrame
        rename!(base, var.varname => "base")

        pulse = load(joinpath(output_dir, "results", "model_2", "Smoke_$(var.varname).csv")) |>
                @filter(_.time > 2019) |>
                DataFrame
        rename!(pulse, var.varname => "pulse")

        join_fields = "country" in names(base) ? [:time, :trialnum, :country] : [:time, :trialnum]
        df = innerjoin(base, pulse, on = join_fields)
        insertcols!(df, :value => (df.pulse .- df.base) ./ (pulse_size * GtC_to_tons_CO2)) # pulse size is in GtC and we want tons CO2 so we divide by (pulse size * GtC_to_tons_CO2)
        select!(df, Not([:base, :pulse]))

        df |> save(joinpath(output_dir, "$(var.varname)_per_ton_CO2.csv"))

        # Make figure
        df = df |>
                @groupby({_.time}) |>
                @map({
                    key(_)...,
                    q05 = quantile(_.value, 0.05),
                    mean = mean(_.value),
                    median = quantile(_.value, 0.5),
                    q95 = quantile(_.value, 0.95),
                    q25 = quantile(_.value, 0.25),
                    q75 = quantile(_.value, 0.75)
                }) |>
                DataFrame

        df.time = Date.(df.time)
        df |> @vlplot(
                config = {
                    font = "Arial",
                    style = {cell = {stroke = :transparent}},
                    axis = {
                        labelFontSize = 7,
                        titleFontWeight = :normal,
                        titleFontSize = 7,
                        domainColor = :black,
                        tickColor = :black,
                        gridColor = {
                            value = "#ddd"
                        },
                        gridOpacity = {
                            condition = {
                                test = "datum.value===0",
                                value = 1
                            },
                            value = 0
                        }
                    },
                    legend = {labelFontSize = 7, titleFontSize = 7},
                    text = {fontSize = 7},
                    title = {fontSize = 8, anchor = :start}
                },
                title = "$(var.title)",
                height = 200,
                width = 500,
                x = {"time:t", timeUnit = "utcyear", title = "Year"},
                layer = [
                        @vlfrag(
                            mark = {:errorband, opacity = 0.2},
                            y = {"q05:q", axis = {grid = true, format = "0.1e"}, title = "$(var.ylabel)"},
                            y2 = "q95:q",
                        ),
                        @vlfrag(
                            mark = {:errorband, opacity = 0.3},
                            y = {"q25:q", axis = {grid = true, format = "0.1e"}, title = "$(var.ylabel)"},
                            y2 = "q75:q"
                        ),
                        @vlfrag(
                            mark = {:line},
                            y = {"median:q", title = "$(var.ylabel)", axis = {format = "0.1e"}},
                        )
                    ]
            ) |> save(joinpath(figure_dir, "$(var.varname).png"), ppi = 300)
    end
end

# Statistics across trials and emissions years
df_all = DataFrame()
for varname in [var.varname for var in variable_list]
    
    if varname in [:excess_deaths_smoke, :excess_deaths_usa]
        unit = "persons per ton CO2"
    elseif varname == :temperature
        unit = "degC per ton CO2"
    end

    for year in emissions_years
        
        output_dir = joinpath(output_root, "emissions_year_$(year)")
        df = load(joinpath(output_dir, "$(varname)_per_ton_CO2.csv")) |> DataFrame
        df = df |>
                    @groupby({_.time}) |>
                    @map({
                        key(_)...,
                        mean = mean(_.value),
                        stdev = std(_.value)
                    }) |>
                    DataFrame
        insertcols!(df, :stderr => df.stdev ./ sqrt(num_trials))
        insertcols!(df, :samplesize => num_trials)
        insertcols!(df, :emissions_year => year)
        insertcols!(df, :variable => varname)
        insertcols!(df, :unit => unit)
        append!(df_all, df)

    end
end

df_all |> save(joinpath(output_root, "summary_statistics_per_ton_CO2.csv"))

# Graphs of statistics across emissions years
for var in variable_list

    df = df_all |> @filter(_.variable == var.varname) |> DataFrame
    df.time = Date.(df.time)

    df |> @vlplot(
                config = {
                        font = "Arial",
                        style = {cell = {stroke = :transparent}},
                        axis = {
                            labelFontSize = 7,
                            titleFontWeight = :normal,
                            titleFontSize = 7,
                            domainColor = :black,
                            tickColor = :black,
                            gridColor = {
                                value = "#ddd"
                            },
                            gridOpacity = {
                                condition = {
                                    test = "datum.value===0",
                                    value = 1
                                },
                                value = 0
                            }
                        },
                        legend = {labelFontSize = 7, titleFontSize = 7},
                        text = {fontSize = 7},
                        title = {fontSize = 8, anchor = :start}
                    },
                    mark = {:line},
                    title = "$(var.title)",
                    height = 200,
                    width = 500,
                    x = {"time:t", timeUnit = "utcyear", title = "Year"},
                    y = {"mean:q", title = "$(var.ylabel)", axis = {format = "0.1e"}},
                    color = {"emissions_year:o", title = "Emissions Year"}
            ) |> save(joinpath(figures_root, "means_all_emissions_years_$(var.varname)_per_ton_CO2.png"), ppi = 300)
end

