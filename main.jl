module main
push!(LOAD_PATH, pwd())
using LinearAlgebra
using DifferentialEquations
include("modules/wigner.jl")
include("modules/build.jl")
include("modules/opendynamics.jl")
include("modules/fisher.jl")
using .wigner
using .build
using .opendynamics
using .fisher
using Printf
using DelimitedFiles
using Arpack
using SparseArrays
using ExponentialUtilities


Nfock=100            # Size of the Fock space
N=800               # Finite differences
L=40                # Size of the phase space
#xav=-2.0           # Average position of the initial coherent state
#pav=2.0            # Average momentum of the initial coherent state

#KERR PARAMETERS
Delta=1.0          # Parameter of the Kerr Hamiltonian
epsilon0=0.835        # Quench parameter of the Kerr Hamiltonian  (initial)
epsilonf=0.207      # Quench parameter of the Kerr Hamiltonian (final)
K=0.1               # Parameter of the Kerr Hamiltonian

#
tm = 4.0            # Maximum time for survivalp function
tint = 0.01         # Time interval for the survivalp function
acc = 1e-17         # Accuraccy goal for the differential equations

#Iop = Matrix{ComplexF64}(I, Nfock+1, Nfock+1)
#*********************************SPARSE OPERATORS ****************************************
#Annihilation and creation operators
as = build.destroy_sparse(Nfock)
ads = adjoint(as)

# Other operators usefuel for the Kerr Hamiltonian and the open dynamics
as2=as*as
ads2=ads*ads
n1s= ads*as
n2s=ads2*as2
n3s=as2+ads2

# X and P operators
pops = -1*im/sqrt(2.0)*(as-ads)
xops = 1/sqrt(2.0)*(as+ads)

#Operators for expectation values and Hilbert-Schmidt distance
Aop  = n1s
sigma = n1s

#Jump operators and jump parameters for the open dynamics.
#BE CAREFUL: the order of the jump operators and jump parameters must be the same.
jumpop = [as2,as]
jumppar = [0.0,0.005]
#*******************************************************************************************


#=
############# SURVIVAL PROBABILITY, LOSCHMIDT ECHO, EXPECTATION VALUE, HILBERT-SCHMIDT DISTANCE AND QFI ############
#HOW TO USE IT:
#1st argument in survivalp is the size of the Fock space, Nfock.
#2nd argument is the Hamiltonian, H2, which is used to calculate the time evolution of the density matrix.
#3rd argument is the initial density matrix, rho0.
#4th argument is the jump parameters, jumppar, which are used to calculate the dissipative contribution to the time evolution of the density matrix.
#5th argument is the jump operators, jumpop, which are used to calculate the dissipative contribution to the time evolution of the density matrix.
#6th argument in survivalp is the operator Aop, which is used to calculate the expectation value of the operator Aop at each time step.  <A> = Tr(A rho(t))
#The 7th argument is the operator sigma, which is used to calculate the Hilbert-Schmidt distance between the density matrix at each time step and the operator sigma. 
#The 8th argument is the maximum time for the simulation
#The 9th argument is the time interval for calculating quantities. 
#The 10th argument is the accuracy goal for the differential equations.

#**************************************** QUANTUM QUANTITIES ****************************************

#--------------- Initial state ----------------
H1 = -Delta * n1s + K * n2s - epsilon0 * n3s
rho0 = build.initialrhoGS(Matrix(H1))

#---------------FINAL  Hamiltonian ------------------
H2 = -Delta * n1s + K * n2s - epsilonf * n3s

quantities = [:sp, :lecho, :expval, :hsdist, :qfi]

outfiles = Dict(
    :sp     => "output/Survival/sp.dat",
    :lecho  => "output/Loschmidt/lecho.dat",
    :expval => "output/Expectation/expval.dat",
    :hsdist => "output/HS-distance/hsdist.dat",
    :qfi    => "output/QFI/qfi.dat"
)
opendynamics.survivalp(Nfock, H2, rho0, jumppar, jumpop, Aop, sigma, tm, tint, acc;
    quantities = quantities,
    outfiles = outfiles
)

#****************************************************************************************************
=#

for K in [0.1]
#for K in [0.01,0.0125,0.015,0.0175,0.02,0.0225,0.025,0.0275,0.03,0.0325,0.035,0.0375]
#for K in [0.0425,0.045,0.0475,0.05,0.0525,0.055,0.0575,0.06,0.0625,0.065,0.0675]
#for K in [0.075,0.0775,0.08,0.0825,0.085,0.0875,0.09,0.0925,0.095,0.0975,0.11,0.12,0.13,0.14,0.15,0.16,0.17,0.18,0.19,0.2]
    println("========================================")
    println("Running simulation for K = $K")
    println("========================================")

#************************ QUENCHING DYNAMICS ********************************
#--------------- Initial state ----------------
H1 = -Delta * n1s + K * n2s - epsilon0 * n3s
rho0 = build.initialrhoGS(Matrix(H1))

#---------------FINAL  Hamiltonian ------------------
H2 = -Delta * n1s + K * n2s - epsilonf * n3s

#--------------- Time parameters --------------
tf = 5.0
dt = 0.01

#--------------- Time evolution ---------------
times, rhos = opendynamics.rho_trajectory(H2,rho0,jumppar,jumpop,tf,dt;acc=acc)


#--------------- Output filename --------------
filename = "RWN-De=$(Delta)-K=$(K)-ei=$(epsilon0)-ef=$(epsilonf)-open-a=$(jumppar[2])-a2=$(jumppar[1]).dat"

#--------------- Relative Wigner negativity ---
results_file = opendynamics.relative_wigner_negativity_from_trajectory(
    Nfock, rhos, times, L, N, K;
    eps=1e-16,
    outdir="/home/gustavo/Escritorio/DQPT-in-Kerr-Oscillators/output/WignerRel/Quench3",
    filename=filename,
    tmin=0.0,
    tmax=tf,
    prefactor = 2*pi
)

#*************************************************************************
end

#=
#************************* Fisher Zeros ***********************************
#--------------- Initial state ----------------
H1 = -Delta*n1s + K*n2s - epsilon0*n3s
rho0 = build.initialrhoGS(Matrix(H1))

#--------------- Final Hamiltonian ------------
H2 = -Delta*n1s + K*n2s - epsilonf*n3s

#--------------- Spectral coefficients ---------
#Fisher coefficients are calculated from the initial density matrix and the final Hamiltonian. The eigenvalues and coefficients are used to construct the Loschmidt functions.
evals, coef2 = opendynamics.FisherCoefficients(rho0, H2)
println("Normalization: ", sum(coef2))

#--------------- Loschmidt functions ----------
hbar = 1.0
G, Gp, LogAbsG = opendynamics.MakeLoschmidtFunctions(evals, coef2, hbar)

#--------------- Complex plane ----------------
times = range(0.0, 10.0, step=0.01)
betas = range(-0.1, 0.6, step=0.01)

#--------------- Numerical parameters ---------
ntcells = 200
nbcells = 100
nContour = 100
#600,400,400
#--------------- Rate function ----------------


densityData = opendynamics.RateFunctionData(LogAbsG, times, betas, K)


#--------------- Fisher zeros -----------------

zerosData = opendynamics.LocateFisherZeros(G, Gp,
    [minimum(times), maximum(times)],
    [minimum(betas), maximum(betas)],
    ntcells,
    nbcells,
    nContour
)

#--------------- Output directory -------------
outdir = "output/FisherZeros"
mkpath(outdir)
#--------------- Export data ------------------

filename1 = joinpath(outdir,
    "RateFunction_Delta_$(Delta)_K=$(K)_e2i=$(epsilon0)_e2f=$(epsilonf).dat"
)

filename2 = joinpath(outdir,
    "FisherZeros_Delta_$(Delta)_K=$(K)_e2i=$(epsilon0)_e2f=$(epsilonf).dat"
)

open(filename1, "w") do io
    for row in densityData
        println(io, row[1], " ", row[2], " ", row[3])
    end
end

open(filename2, "w") do io
    for row in zerosData
        println(io, row[1], " ", row[2], " ", Int(row[3]))
    end
end

nz = opendynamics.NzerosCell(G, Gp,
    [0.0, 10.0],
    [-1.0, 1.0],
    3000
)

println("Total number of Fisher zeros: ", nz)
#************************************************************************
=#


# ------  Printing results ----------------
println("Size of the Fock space: ", Nfock)
println("Number of subintervals for the finite difference: ",N)
# -----------------------------------------


end


