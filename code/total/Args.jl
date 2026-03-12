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
    "--m"
    help = "Azimuthal number. Should be >=0. Default: 2"
    arg_type = Int64
    default = 2
    "--nmax"
    help = "Maximum radial number of the basis elements. Default: 15"
    arg_type = Int64
    default = 5


    "--ad"
    help = "Characteristic length of the disk component of the gas. Default: 1.0"
    arg_type = Float64
    default = 1.0
    "--ab"
    help = "Characteristic length of the bulge component of the gas. Default: 0.1"
    arg_type = Float64
    default = 0.1
    "--ah"
    help = "Characteristic length of the halo component of the gas. Default: 2.0"
    arg_type = Float64
    default = 2.0
    "--Md"
    help = "Total mass of the disk component of the gas. Default: 1.0"
    arg_type = Float64
    default = 1.0
    "--Mb"
    help = "Total mass of the bulge component of the gas. Default: 0.0"
    arg_type = Float64
    default = 0.0
    "--Mh"
    help = "Total mass of the halo component of the gas. Default: 0.0"
    arg_type = Float64
    default = 0.0
    "--eps"
    help = "Strength of the pressure component of the gas disk. For a gas disk-only model, this equals the absolute value of the ratio of the internal energy over the total energy. Default: 0.1"
    arg_type = Float64
    default = 0.1
    "--Gamma"
    help = "Polytropic index for the disk component of the gas. Default: 4/3"
    arg_type = Float64
    default = 4.0/3.0
    "--nbxi"
    help = "Number of integration nodes in xi-space for the response matrix of the gas component. Default: 200"
    arg_type = Int64
    default = 100


    "--bc"
    help = "Characteristic length of the stellar disk. Default: 1.0"
    arg_type = Float64
    default = 1.0
    "--M"
    help = "Total mass of the stellar disk. Default: 1.0"
    arg_type = Float64
    default = 1.0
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

end
parsed_args = parse_args(tabargs)

const HAS_GAS = parsed_args["gas"]
const HAS_STARS = parsed_args["stars"]
const G = parsed_args["G"]
const m = parsed_args["m"]
const nmax = parsed_args["nmax"]
const nbasis = nmax + 1

@assert (G > 0.0) "ERROR : G <= 0.0"
@assert (m >= 0) "ERROR : m < 0"
@assert (nmax >= 0) "ERROR : nmax < 0"
@assert (HAS_GAS || HAS_STARS) "ERROR : No gas and no stars"


# Parameters of the gas model
const ad = parsed_args["ad"]
const ab = parsed_args["ab"]
const ah = parsed_args["ah"]
const Md = parsed_args["Md"]
const Mb = parsed_args["Mb"]
const Mh = parsed_args["Mh"]
const eps = parsed_args["eps"]
const exp_polytrope = parsed_args["Gamma"]
const pref_polytrope = (G * Md) / (3 * exp_polytrope * ad) * eps / (Md/(2*pi* ad^2))^(exp_polytrope-1)
const nbxi = parsed_args["nbxi"]

@assert (ad > 0.0) "ERROR : ad <= 0.0"
@assert (ab > 0.0) "ERROR : ab <= 0.0"
@assert (ah > 0.0) "ERROR : ah <= 0.0"
@assert (Md >= 0.0) "ERROR : Md < 0.0"
@assert (Mb >= 0.0) "ERROR : Mb < 0.0"
@assert (Mh >= 0.0) "ERROR : Mh < 0.0"
@assert (eps >= 0.0) "ERROR : eps < 0.0"
@assert (nbxi > 0) "ERROR : nxi <= 0"


# Parameters of the stellar model
const bc = parsed_args["bc"]
const M = parsed_args["M"]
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

@assert (bc > 0.0) "ERROR : bc <= 0.0"
@assert (M >= 0.0) "ERROR : M < 0.0"
@assert (m >= 0) "ERROR : mM < 0"
@assert (n1max >= 0) "ERROR : n1max < 0"
@assert (Ku > 0) "ERROR : Ku <= 0"
@assert (Kv > 0) "ERROR : Kv <= 0"
@assert (Kw > 0) "ERROR : Kw <= 0"
@assert (KuTruncation > 0) "ERROR : KuTruncation <= 0"
