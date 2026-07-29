const src_dir = @__DIR__

##################################################
# Parsing of the command-line arguments
##################################################
tabargs = ArgParseSettings()
@add_arg_table! tabargs begin
    "--gas"
    help = "The model contains gas. Default: true"
    arg_type = Bool
    default = true
    "--stars"
    help = "The model contains stars. Default: false"
    arg_type = Bool
    default = false
    "--G"
    help = "Gravitational constant. Default: 1.0"
    arg_type = Float64
    default = 1.0
    "--M"
    help = "Total mass of the system. Default: 1.0"
    arg_type = Float64
    default = 1.0
    # "--M_disk"
    # help = "Total mass of the disk. Default: 1.0"
    # arg_type = Float64
    # default = 1.0
    "--a"
    help = "Characteristic length of the system. Default: 1.0"
    arg_type = Float64
    default = 1.0
    "--m"
    help = "Azimuthal number. Should be >=0. Default: 2"
    arg_type = Int64
    default = 2
    "--nmax"
    help = "Maximum radial number of the basis elements. Default: 15"
    arg_type = Int64
    default = 5


    "--f_star"
    help = "Mass fraction of the stars in the disk. Default: 0.0"
    arg_type = Float64
    default = 0.0
    "--f_disk"
    help = "Mass fraction of the disk in the total system. Default: 1.0"
    arg_type = Float64
    default = 1.0
    "--eps"
    help = "Strength of the pressure component of the gas disk. For a gas disk-only model, this equals the absolute value of the ratio of the internal energy over the total energy. Default: 0.1"
    arg_type = Float64
    default = 0.1
    # "--eps0"
    # help = "Strength of the pressure component of the gas disk. For a gas disk-only model, this equals the absolute value of the ratio of the internal energy over the total energy. Default: 0.1"
    # arg_type = Float64
    # default = 0.1
    "--Gamma"
    help = "Polytropic index for the disk component of the gas. Default: 4/3"
    arg_type = Float64
    default = 4.0/3.0
    "--nbxi"
    help = "Number of integration nodes in xi-space for the response matrix of the gas component. Default: 200"
    arg_type = Int64
    default = 100


    "--mM"
    help = "Anisotropy of the stellar thin disk (Miyamoto 1971). Isotropic: 0, Fully circular: +Inf. Default: 0"
    arg_type = Int64
    default = 0
    "--alphaM"
    help = "Rotational parameter of the stellar thin disk (Miyamoto 1971). Non-rotating: 0.0"
    arg_type = Float64
    default = 0.0
    "--n1max"
    help = "Maximum number of radial resonances to consider. Default: 5"
    arg_type = Int64
    default = 20
    "--Ku"
    help = "Number of u integration sample points. Default: 200"
    arg_type = Int64
    default = 200
    "--Kv"
    help = "TODO. Default: 200"
    arg_type = Int64
    default = 200
    "--Kw"
    help = "TODO. Default: 200"
    arg_type = Int64
    default = 200
    "--VMAPN"
    help = "TODO. Default: 2"
    arg_type = Int64
    default = 2
    "--KuTruncation"
    help = "TODO. Default: 1000"
    arg_type = Int64
    default = 1000
    "--VERBOSE"
    help = "TODO. Default: 1"
    arg_type = Int64
    default = 1
    "--OVERWRITE"
    help = "TODO. Default: false"
    arg_type = Bool
    default = false
    "--ADAPTIVEKW"
    help = "TODO. Default: false"
    arg_type = Bool
    default = false

    "--growth_rate_min"
    help = "Lower bound in growth rate for the mode searching region. Default: 0.1"
    arg_type = Float64
    default = 0.01
    "--growth_rate_max"
    help = "Upper bound in growth rate for the mode searching region. Default: 3.0"
    arg_type = Float64
    default = 3.0
    "--pattern_speed_min"
    help = "Lower bound in pattern speed for the mode searching region. Default: -3.0"
    arg_type = Float64
    default = -3.0
    "--pattern_speed_max"
    help = "Upper bound in pattern speed for the mode searching region. Default: 3.0"
    arg_type = Float64
    default = 3.0

    "--Lmax"
    help = "Radial extent of the plot for the mode shapes. Default: 2.0"
    arg_type = Float64
    default = 2.0

end
parsed_args = parse_args(tabargs)

const HAS_GAS = parsed_args["gas"]
const HAS_STARS = parsed_args["stars"]
const G = parsed_args["G"]
const Mtot = parsed_args["M"]
# const M_d = parsed_args["M_disk"]
const ac = parsed_args["a"]
const m = parsed_args["m"]
const nmax = parsed_args["nmax"]
const nbasis = nmax + 1

@assert (G > 0.0) "ERROR : G <= 0.0"
@assert (Mtot > 0.0) "ERROR : M <= 0.0"
# @assert (M_d > 0.0) "ERROR : M_disk <= 0.0"
@assert (ac > 0.0) "ERROR : a <= 0.0"
@assert (m >= 0) "ERROR : m < 0"
@assert (nmax >= 0) "ERROR : nmax < 0"
@assert (HAS_GAS || HAS_STARS) "ERROR : No gas and no stars"


# Parameters of the gas model

const f_star = (!HAS_GAS ? 1.0 : (!HAS_STARS ? 0.0 : parsed_args["f_star"]))
const f_disk = parsed_args["f_disk"]

const M_d = Mtot * f_disk
const M_s = M_d * f_star
const M_g = M_d * (1.0 - f_star)
const M_h = Mtot * (1.0 - f_disk)

# const M_s = M_d * f_star
# const M_g = M_d * (1.0 - f_star)
# const Mtot = M_d / f_disk
# const M_h = Mtot - M_d

const eps = parsed_args["eps"]
const exp_polytrope = parsed_args["Gamma"]
const pref_polytrope = (3 - 2*(1-f_star)*f_disk) * (G * Mtot) / (3 * exp_polytrope * ac) * eps / (M_g/(2*pi* ac^2))^(exp_polytrope-1)
# const eps0 = parsed_args["eps0"]
# const exp_polytrope = 4.0/3.0
# const pref_polytrope = (G * Mtot) / (4.0 * ac) * eps0 / (Mtot/(2*pi* ac^2))^(1.0/3.0)
const nbxi = parsed_args["nbxi"]


@assert (f_star >= 0.0) "ERROR : f_star < 0.0"
@assert (f_star <= 1.0) "ERROR : f_star > 1.0"
# @assert (f_disk >= 0.0) "ERROR : f_disk < 0.0"
@assert (f_disk > 0.0) "ERROR : f_disk <= 0.0"
@assert (f_disk <= 1.0) "ERROR : f_disk > 1.0"
@assert (eps >= 0.0) "ERROR : eps < 0.0"
@assert (nbxi > 0) "ERROR : nxi <= 0"


# Parameters of the stellar model
const mM = parsed_args["mM"]
const alphaM = parsed_args["alphaM"]
const n1max = parsed_args["n1max"]
const Ku = parsed_args["Ku"]
const Kv = parsed_args["Kv"]
const Kw = parsed_args["Kw"]
const VMAPN = parsed_args["VMAPN"]
const KuTruncation = parsed_args["KuTruncation"]
const VERBOSE = parsed_args["VERBOSE"]
const OVERWRITE = parsed_args["OVERWRITE"]
const ADAPTIVEKW = parsed_args["ADAPTIVEKW"]

@assert (mM >= 0) "ERROR : mM < 0"
@assert (n1max >= 0) "ERROR : n1max < 0"
@assert (Ku > 0) "ERROR : Ku <= 0"
@assert (Kv > 0) "ERROR : Kv <= 0"
@assert (Kw > 0) "ERROR : Kw <= 0"
@assert (KuTruncation > 0) "ERROR : KuTruncation <= 0"


# Region of mode searching
const growth_rate_min = parsed_args["growth_rate_min"]
const growth_rate_max = parsed_args["growth_rate_max"]
const pattern_speed_min = parsed_args["pattern_speed_min"]
const pattern_speed_max = parsed_args["pattern_speed_max"]


# Plotting of mode shape
const Lmax = parsed_args["Lmax"]