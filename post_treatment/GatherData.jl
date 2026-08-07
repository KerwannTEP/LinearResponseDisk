using HDF5 
using ArgParse
using Glob
using Plots 
using LaTeXStrings

##################################################
# Parsing of the command-line arguments
##################################################
tabargs = ArgParseSettings()
@add_arg_table! tabargs begin
    "--eps0"
    help = "Strength of the pressure component of the gas disk. For a gas disk-only model, this equals the absolute value of the ratio of the internal energy over the total energy. Default: 0.1"
    arg_type = Float64
    default = 0.1
    "--m"
    help = "Azimuthal number. Should be >=0. Default: 2"
    arg_type = Int64
    default = 2
    "--mM"
    help = "Anisotropy of the stellar thin disk (Miyamoto 1971). Isotropic: 0, Fully circular: +Inf. Default: 0"
    arg_type = Int64
    default = 30
    "--alphaM"
    help = "Rotational parameter of the stellar thin disk (Miyamoto 1971). Non-rotating: 0.0"
    arg_type = Float64
    default = 0.0

    end
parsed_args = parse_args(tabargs)

const eps0 = parsed_args["eps0"]
const m = parsed_args["m"]
const mM = parsed_args["mM"]
const alphaM = parsed_args["alphaM"]

function treat_data()

    folder = "../code/total/data/temp/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/"
    
    list_files = glob("*.hf5", folder)
    nbpq = length(list_files)

    # Sort by modification time 
    # I.e. this list is in the same order as in the bash script creation
    list_files = sort(list_files, by = f -> stat(f).mtime)

    tab_f_star = zeros(Float64, nbpq) # X
    tab_f_disk = zeros(Float64, nbpq) # Y
    tab_re_omega = zeros(Float64, nbpq)
    tab_im_omega = zeros(Float64, nbpq)
    tab_overlap_rad = zeros(Float64, nbpq)
    tab_overlap_ang = zeros(Float64, nbpq)
    tab_gas_arm_width = zeros(Float64, nbpq)
    tab_stellar_arm_width = zeros(Float64, nbpq)

    for (i, namefile) in enumerate(list_files)

        file = h5open(namefile, "r")
        f_star = read(file, "f_star")
        f_disk = read(file, "f_disk")
        omega = read(file, "omega")
        overlap_rad = read(file, "overlap_rad")
        overlap_ang = read(file, "overlap_ang")
        gas_arm_width = read(file, "gas_arm_width")
        stellar_arm_width = read(file, "stellar_arm_width")
        close(file)

        # println((f_disk, f_star))

        tab_f_star[i] = f_star
        tab_f_disk[i] = f_disk
        tab_re_omega[i] = real(omega)
        tab_im_omega[i] = imag(omega)
        tab_overlap_rad[i] = overlap_rad
        tab_overlap_ang[i] = overlap_ang
        tab_gas_arm_width[i] = gas_arm_width
        tab_stellar_arm_width[i] = stellar_arm_width

    end

    tab_unique_f_star = unique(tab_f_star) # X
    tab_unique_f_disk = unique(tab_f_disk) # Y


    mkpath("../data/map_omega/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../data/map_omega/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/data_map_omega.hf5"

    file = h5open(namefile, "w")
    write(file, "tab_f_star", tab_f_star)
    write(file, "tab_f_disk", tab_f_disk)
    write(file, "tab_re_omega", tab_re_omega)
    write(file, "tab_im_omega", tab_im_omega)
    write(file, "tab_overlap_rad", tab_overlap_rad)
    write(file, "tab_overlap_ang", tab_overlap_ang)
    write(file, "tab_gas_arm_width", tab_gas_arm_width)
    write(file, "tab_stellar_arm_width", tab_stellar_arm_width)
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

    mkpath("../figs/map_omega/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_omega/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_im_omega.pdf"
    savefig(plt1, namefile)

    plt2 = contourf(tab_unique_f_star, tab_unique_f_disk, tab_re_omega,
                    xlabel=L"M_{\star}/M_{\mathrm{d}}",
                    ylabel=L"M_{\mathrm{d}}/M_{\mathrm{tot}}",
                    frame=:box, color=:viridis, 
                    xlims=(0, 1), 
                    ylims=(0, 1),
                    title="Re[ω]",
                    legend=true);

    mkpath("../figs/map_omega/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_omega/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_re_omega.pdf"
    savefig(plt2, namefile)

    plt3 = contourf(tab_unique_f_star, tab_unique_f_disk, tab_overlap_rad,
                    xlabel=L"M_{\star}/M_{\mathrm{d}}",
                    ylabel=L"M_{\mathrm{d}}/M_{\mathrm{tot}}",
                    frame=:box, color=:viridis, 
                    xlims=(0, 1), 
                    ylims=(0, 1),
                    title=L"\mathcal{Radial overlap} \ \mathcal{R}",
                    legend=true);

    mkpath("../figs/map_overlap/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_overlap/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_overlap_rad.pdf"
    savefig(plt3, namefile)

    plt4 = contourf(tab_unique_f_star, tab_unique_f_disk, tab_overlap_ang,
                    xlabel=L"M_{\star}/M_{\mathrm{d}}",
                    ylabel=L"M_{\mathrm{d}}/M_{\mathrm{tot}}",
                    frame=:box, color=:viridis, 
                    xlims=(0, 1), 
                    ylims=(0, 1),
                    title=L"\mathcal{Angular shift} \ \mathcal{A}",
                    legend=true);

    mkpath("../figs/map_overlap/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_overlap/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_overlap_ang.pdf"
    savefig(plt4, namefile)

    plt5 = contourf(tab_unique_f_star, tab_unique_f_disk, tab_gas_arm_width,
                    xlabel=L"M_{\star}/M_{\mathrm{d}}",
                    ylabel=L"M_{\mathrm{d}}/M_{\mathrm{tot}}",
                    frame=:box, color=:viridis, 
                    xlims=(0, 1), 
                    ylims=(0, 1),
                    title="Width of gas disk arms",
                    legend=true);

    mkpath("../figs/map_arm_width/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_arm_width/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_arm_width_gas.pdf"
    savefig(plt5, namefile)

    plt6 = contourf(tab_unique_f_star, tab_unique_f_disk, tab_stellar_arm_width,
                    xlabel=L"M_{\star}/M_{\mathrm{d}}",
                    ylabel=L"M_{\mathrm{d}}/M_{\mathrm{tot}}",
                    frame=:box, color=:viridis, 
                    xlims=(0, 1), 
                    ylims=(0, 1),
                    title="Width of stellar disk arms",
                    legend=true);

    mkpath("../figs/map_arm_width/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/")
    namefile="../figs/map_arm_width/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/map_arm_width_stellar.pdf"
    savefig(plt6, namefile)

    display(plt1)
    readline()

    display(plt2)
    readline()

    display(plt3)
    readline()

    display(plt4)
    readline()

    display(plt5)
    readline()

    display(plt6)
    readline()

    return nothing

end

treat_data()