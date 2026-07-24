using HDF5
using ArgParse
using Plots
using LaTeXStrings

##################################################
# Parsing of the command-line arguments
##################################################
tabargs = ArgParseSettings()
@add_arg_table! tabargs begin
    "--eps"
        arg_type = Float64
        default = 0.1
    "--m"
        arg_type = Int64
        default = 2
    "--mM"
        arg_type = Int64
        default = 30
    "--alphaM"
        arg_type = Float64
        default = 0.0
    "--logfile"
        help = "Path to log file"
        arg_type = String
        default = "log.txt"
end

parsed_args = parse_args(tabargs)

const eps = parsed_args["eps"]
const m = parsed_args["m"]
const mM = parsed_args["mM"]
const alphaM = parsed_args["alphaM"]
const logfile = parsed_args["logfile"]

##################################################
# Parse the log file
##################################################
function parse_log_file(filename::String)

    tab_f_star = Float64[]
    tab_f_disk = Float64[]
    tab_re_omega = Float64[]
    tab_im_omega = Float64[]
    tab_overlap = Float64[]

    current_f_star = nothing
    current_f_disk = nothing

    # Precompile regex
    re_params = r"f_star=([0-9.eE+-]+)\s+f_disk=([0-9.eE+-]+)"
    re_mode   = r"Dominant mode\s*:\s*([0-9.eE+-]+)\s*\+\s*([0-9.eE+-]+)im"
    re_nomode = r"Dominant mode\s*:\s*No modes"
    re_over   = r"Overlap value\s*:\s*([0-9.eE+-]+)"

    open(filename, "r") do io
        for rawline in eachline(io)

            line = strip(rawline)

            # --- PARAMETERS ---
            m = match(re_params, line)
            if m !== nothing
                current_f_star = parse(Float64, m.captures[1])
                current_f_disk = parse(Float64, m.captures[2])
                continue
            end

            # --- NO MODE ---
            m = match(re_nomode, line)
            if m !== nothing
                if current_f_star !== nothing
                    push!(tab_f_star, current_f_star)
                    push!(tab_f_disk, current_f_disk)
                    push!(tab_re_omega, 0.0)
                    push!(tab_im_omega, 0.0)

                    push!(tab_overlap, -2.0)

                end
                continue
            end

            # --- COMPLEX MODE ---
            m = match(re_mode, line)
            if m !== nothing
                if current_f_star !== nothing
                    re = parse(Float64, m.captures[1])
                    im = parse(Float64, m.captures[2])

                    push!(tab_f_star, current_f_star)
                    push!(tab_f_disk, current_f_disk)
                    push!(tab_re_omega, re)
                    push!(tab_im_omega, im)

                    # --- OVERLAP ---
                    mo = match(re_over, line)
                    if mo !== nothing
                        ov = parse(Float64, m.captures[1])
                        push!(tab_overlap, ov)
                    else 
                        push!(tab_overlap, -2.0)
                    end

                end
                continue
            end

        end
    end



    tab_unique_f_star = unique(tab_f_star) # X
    tab_unique_f_disk = unique(tab_f_disk) # Y

    mkpath("../data/map_omega/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../data/map_omega/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/data_map_omega.hf5"

    file = h5open(namefile, "w")
    write(file, "tab_f_star", tab_f_star)
    write(file, "tab_f_disk", tab_f_disk)
    write(file, "tab_re_omega", tab_re_omega)
    write(file, "tab_im_omega", tab_im_omega)
    write(file, "tab_overlap", tab_overlap)
    write(file, "tab_unique_f_star", tab_unique_f_star)
    write(file, "tab_unique_f_disk", tab_unique_f_disk)
    close(file)


    plt1 = contourf(tab_unique_f_star, tab_unique_f_disk, tab_im_omega,
                    xlabel=L"M_{\star}/M_{\mathrm{d}}",
                    ylabel=L"M_{\mathrm{d}}/M_{\mathrm{tot}}",
                    frame=:box, color=:viridis, 
                    xlims=(0, 1), 
                    ylims=(0, 1),
                    title="Im[ω]",
                    legend=true);

    mkpath("../figs/map_omega/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_omega/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_im_omega.pdf"
    savefig(plt1, namefile)

    plt2 = contourf(tab_unique_f_star, tab_unique_f_disk, tab_re_omega,
                    xlabel=L"M_{\star}/M_{\mathrm{d}}",
                    ylabel=L"M_{\mathrm{d}}/M_{\mathrm{tot}}",
                    frame=:box, color=:viridis, 
                    xlims=(0, 1), 
                    ylims=(0, 1),
                    title="Re[ω]",
                    legend=true);

    mkpath("../figs/map_omega/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_omega/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_re_omega.pdf"
    savefig(plt2, namefile)

    plt3 = contourf(tab_unique_f_star, tab_unique_f_disk, tab_overlap,
                    xlabel=L"M_{\star}/M_{\mathrm{d}}",
                    ylabel=L"M_{\mathrm{d}}/M_{\mathrm{tot}}",
                    frame=:box, color=:viridis, 
                    xlims=(0, 1), 
                    ylims=(0, 1),
                    title=L"\mathcal{Overlap} \ \mathfrak{O}",
                    legend=true);

    mkpath("../figs/map_overlap/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_overlap/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_overlap.pdf"
    savefig(plt3, namefile)

    display(plt1)
    readline()

    display(plt2)
    readline()

    display(plt3)
    readline()

    return nothing

end


parse_log_file(logfile)