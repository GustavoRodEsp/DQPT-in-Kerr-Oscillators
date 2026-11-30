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

#Nfock, N L, utilizados para el calculo de rate functions/QFI: 70, 600, 40
#Nfock, N L, utilizados para el calculo de wigner functions, open modul: 60, 600, 40
#Nfock, N L, utilizados para el calculo de wigner functions, 1st fig: 40, 500, 10


Nfock=80
#Nfock=80         # Size of the Fock space
N=800            # Finite differences
L=40             # Size of the phase space
#xav=-2.0         # Average position of the initial coherent state
#pav=2.0          # Average momentum of the initial coherent state
Delta=-1.0      # Parameter of the Kerr Hamiltonian
epsilon0=0.4     # Quench parameter of the Kerr Hamiltonian  (initial)
epsilonf=0.835    # Quench parameter of the Kerr Hamiltonian (final)
K=0.1           # Parameter of the Kerr Hamiltonian
nis = 1          # initial state (NFock-1)
tm = 4.0        # Maximum time for survival probability
tint = 0.01      # Time interval for the SP and LE
nshots = 410       # Number of shoots for the Wigner function
tint2 = 0.1      # Time interval for the Wigner function shoots
#tint2 = 0.98    # Time interval for the Wigner function shoots
dper = 2.57/5    # period of the drive
dpar = 0*1.0     # amplitude of the drive
acc = 1e-17      # Accuraccy goal for the differential equations

#optimo hasta el momento: dper=4.1/8, dpar=0.6
# optimo siguiendo logica: (2.57/5)


#  ------ Caulculating Open dynamics----------------
timep=[(i-1)*tint2 for i in 1:nshots]
#outputlist=["output5/wignerfunction"*string(i-1)*"_out.dat" for i in 1:nshots] activar esta
HH = build.HamiltonianKerr(Nfock,Delta,epsilonf,K)
rho0 = build.initialrhoquench(Nfock,epsilon0,Delta,K)


#**********************************DEFINING OPERATORS ************************************
Iop = Matrix{ComplexF64}(I, Nfock+1, Nfock+1)
a    = build.anhilation(Nfock)
ad   = transpose(a)
a2   = a*a
ad2  = ad*ad
pop  = -im/sqrt(2)*(a-ad)
xop  = (1/sqrt(2))*(a+ad)
nop   = ad*a
dop   = ad*a
Aop  = nop
sigma = nop

#jumpop = [a2,a]		     # Jump operators
#jumppar = [0.0 , 0.0]      # Jump parameters
#jumppar = [0.0 , 0.0]      # Jump parameters

#******************************************************************************************




#*********************************SPARSE OPERATORS ****************************************
as = build.destroy_sparse(Nfock)
ads = adjoint(as)

as2=as*as
ads2=ads*ads
n1s= ads*as
n2s=ads2*as2
n3s=as2+ads2
pops = -1*im/sqrt(2.0)*(as-ads)
xops = 1/sqrt(2.0)*(as+ads)
jumpop = [as2,as]
jumppar = [0.0,0.0]
#*******************************************************************************************



#=
#**************************************** QUANTUM (NON-DISSIPATIVE) QUANTITIES ************************************
Nexp = tr(rho0*nop)
outfile_lecho = "output/loschmidt-Delta=$(Delta)-K=$(K)-ei=$(epsilon0)-ef=$(epsilonf)-open-a=$(jumppar[2])-a2=$(jumppar[1]).dat"
sp = opendynamics.survivalp(Nfock,HH,rho0,jumppar,jumpop,dop,dpar,dper,Aop,sigma,tm,tint,acc,outfile_lecho)
#******************************************************************************************************************
=#



############################################################################
#                         QUENCHING DYNAMICS
############################################################################

#--------------- Initial state ----------------
H1 = -Delta * n1s + K * n2s - epsilon0 * n3s
rho0 = build.initialrhoGS(Matrix(H1))

#---------------FINAL  Hamiltonian ------------------
H2 = -Delta * n1s + K * n2s - epsilonf * n3s

#--------------- Time parameters --------------
tf = 4.0
dt = 0.01

#--------------- Time evolution ---------------
times, rhos = opendynamics.rho_trajectory(H2,rho0,jumppar,jumpop,tf,dt;acc=acc)


#--------------- Output filename --------------

filename = "RWN-De=$(Delta)-K=$(K)-ei=$(epsilon0)-ef=$(epsilonf)-open-a=$(jumppar[1])-a2=$(jumppar[2]).dat"

#--------------- Relative Wigner negativity ---

results_file = opendynamics.relative_wigner_negativity_from_trajectory(
    Nfock, rhos, times, L, N, K;
    eps=1e-16,
    outdir="/home/gustavo/Desktop/OPEN/output/",
    filename=filename,
    tmin=0.0,
    tmax=tf,
    prefactor=2*pi
)

############################################################################



# ------  Printing results ----------------
 println("Size of the Fock space: ", Nfock)
 #println("Expectation value <n> of the initial state: ",real(Nexp))
 println("Number of subintervals for the finite difference: ",N)
println("-------------   Go to file output/wignerresults.dat to see the following   ----------------")
println("-------------        - 1st column: time                             ----------------")
println("-------------        - 2nd column: Volume of the Wigner function    ----------------")
println("-------------        - 3rd column: Wigner negativities              ----------------")
println("-- Go to files output/_out.dat to see the shoots of the dynamics of the Wigner function --")
# -----------------------------------------


end


