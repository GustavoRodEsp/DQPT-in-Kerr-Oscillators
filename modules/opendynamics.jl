module opendynamics
push!(LOAD_PATH, pwd())
using LinearAlgebra
using DifferentialEquations
include("wigner.jl")
include("fisher.jl")
include("build.jl")
using .wigner
using .build
using .fisher
using DelimitedFiles
using Arpack
using SparseArrays
using ExponentialUtilities


function survivalp(Nmax, Ham, rho0, jpar, jop, dop, dpar, dper,Aop, sigma, tmax, tint, acc, outfile_lecho)
    timespan = (0.0, tmax)
    function f(u, p, t)

        # Hamiltoniano dependiente del tiempo
        Ht = Ham + dpar * dop * cos(2*pi*t/dper)
        # Parte disipativa
        D = zero(u)
        for i in eachindex(jpar)
            Ji = jop[i]
            JdagJ = Ji' * Ji
            D += jpar[i] * (
                Ji * u * Ji' - 0.5 * (JdagJ * u + u * JdagJ)
            )
        end
        return -1im * (Ht * u - u * Ht) + D
    end

    prob = ODEProblem(f, rho0, timespan)
    save_times = collect(0.0:tint:tmax)
    sol = solve(
        prob,
        Tsit5();
        abstol=acc,
        reltol=acc,
        saveat=save_times,
        alg_hints=[:stiff]
    )

    # ------------------ Output files ------------------
    #outfile_sp     = "output/survivalprobability.dat"
    #outfile_lecho  =  "outputDQPT/Lecho/loschmidt-Delta=1.0-ei=0.207-ef=0.97-open-a=0.001-a2=0.0.dat"
    #outfile_qfi    = "output/fisheropen01.dat"
    #outfile_nexp   = "output/nexp.dat"
    #outfile_hsdist = "output/Hilbert-Schmidt-dist/HS_distance-amp0.dat"

    #mkpath(dirname(outfile_sp))
    mkpath(dirname(outfile_lecho))
    #mkpath(dirname(outfile_qfi))
    #mkpath(dirname(outfile_nexp))
    #mkpath(dirname(outfile_hsdist))

    #open(outfile_sp, "w") do io_sp
    open(outfile_lecho, "w") do io_lecho
    #open(outfile_qfi, "w") do io_qfi
    #open(outfile_nexp, "w") do io_nexp
    #open(outfile_hsdist, "w") do io_hsdist

        for i in eachindex(sol.u)

            t = sol.t[i]
            rhot = sol.u[i]

            # Limpieza numérica: hermiticidad y normalización
            rhot = 0.5 * (rhot + rhot')
            rhot = rhot / real(tr(rhot))

            # ------------------ Survival probability / fidelity ------------------
            sqrtfid = real(tr((rhot^(1/2) * rho0 * rhot^(1/2))^(1/2)))
            sp = sqrtfid^2

            # ------------------ Loschmidt echo ------------------
            lecho = real(tr(rho0 * rhot))

     #       # ------------------ Expectation value ------------------

     #       Aopmean = real(tr(rhot * Aop))

     #      # ------------------ Hilbert-Schmidt distance ------------------

     #      HSdist = sqrt(real(tr(sigma^2) + tr(rhot^2) - 2 * tr(sigma * rhot)))

     #      # ------------------ Quantum Fisher information ------------------

     #      QFI = real(fisher.FisherInf(rhot, Aop))

	  
	    # ------------------ Write files ------------------

     #     println(io_sp, t, " ", round(sp, digits=8))

            println(io_lecho, t, " ",
                round(lecho, digits=8), " ",
                round(sp, digits=8)
            )

     #       println(io_qfi, t, " ", round(QFI, digits=8))

     #      println(io_nexp, t, " ", round(Aopmean, digits=8))

     #       println(io_hsdist, t, " ", round(HSdist, digits=8))
        end
   # end
    end
   # end
   # end
   # end

  #  println("-------------   Go to file ", outfile_sp, " to see the survival probability  ----------------")
    println("-------------   Go to file ", outfile_lecho, " to see the Loschmidt echo and sqrt fidelity   ----------------")
  #  println("-------------   Go to file ", outfile_qfi, " to see the Fisher Information   ----------------")
  #  println("-------------   Go to file ", outfile_nexp, " to see the expectation value of Aop   ----------------")
  #  println("-------------   Go to file ", outfile_hsdist, " to see the Hilbert-Schmidt distance  ----------------")

    return "done"
end

#=
function fishers(Nmax,Ham,rho0,jpar,jop,dop,dpar,dper,Aop,sigma,tmax,tint,acc,tag::AbstractString)
  times=(0.0,tmax)
  f(u,p,t) = -im*((Ham+dpar*dop*cos(2*pi*t/dper))*u-u*(Ham+dpar*dop*cos(2*pi*t/dper))) + jpar[1]*(jop[1]*u*transpose(conj(jop[1])) - (1/2)*(transpose(conj(jop[1]))*jop[1]*u + u*transpose(conj(jop[1]))*jop[1]) ) +  jpar[2]*(jop[2]*u*transpose(conj(jop[2])) - (1/2)*(transpose(conj(jop[2]))*jop[2]*u + u*transpose(conj(jop[2]))*jop[2]) )
 prob = ODEProblem(f,rho0,times)
 sol = solve(prob,abstol = acc,Tsit5(),alg_hints = [:stiff],dt=tint)
    #println("--here --")
 
 nt = floor(Int, tmax/tint)
 surprob = []
 outname = joinpath("output/qfi-thetas", "fisher-$(tag).dat")
 open(outname, "w") do io
 for i in 1:(nt+1)
   rhot = sol(tint*(i-1))
   QFI = fisher.FisherInf(rhot, Aop)
   println(io,tint*(i-1)," ", round(real(QFI),digits=8))
 end
 end
 println("-------------   Go to file $(outname) to see the Fisher Information   ----------------")
  return "done"
end
=#

#=
function sens(Nmax,Ham,rho0,jpar,jop,dop,dpar,dper,a,ad,tmax,tint,acc)

  times=(0.0,tmax)

  f(u,p,t) = -im*((Ham+dpar*dop*cos(2*pi*t/dper))*u-u*(Ham+dpar*dop*cos(2*pi*t/dper))) +
    jpar[1]*(jop[1]*u*transpose(conj(jop[1])) - (1/2)*(transpose(conj(jop[1]))*jop[1]*u + u*transpose(conj(jop[1]))*jop[1]) ) +
    jpar[2]*(jop[2]*u*transpose(conj(jop[2])) - (1/2)*(transpose(conj(jop[2]))*jop[2]*u + u*transpose(conj(jop[2]))*jop[2]) )

  prob = ODEProblem(f,rho0,times)
  sol  = solve(prob,abstol = acc,Tsit5(),alg_hints = [:stiff],dt=tint)

  nt = floor(Int, tmax/tint)
  outname = joinpath("output/sens", "sens-OPEN01.dat")

  # --------- agregado: X, P y lectura de theta_opt(t) ----------
  Xop = (a + ad)/sqrt(2)
  Pop = -im*(a - ad)/sqrt(2)

  # Archivo con columnas: t   QFI   theta_opt(deg)
  thetafile = joinpath("output/qfi-thetas/open01", "qfiOPT-open01.dat")  # <-- cambia al nombre real
  data = readdlm(thetafile)
  tcol = data[:, 1]
  theta_deg_col = data[:, 3]

  # interpolación lineal de theta_opt(deg) como función de t
  function theta_deg_of_t(t::Float64)
      if t <= tcol[1]
          return theta_deg_col[1]
      elseif t >= tcol[end]
          return theta_deg_col[end]
      else
          k = searchsortedlast(tcol, t)
          t1 = tcol[k];     t2 = tcol[k+1]
          y1 = theta_deg_col[k]; y2 = theta_deg_col[k+1]
          return y1 + (y2-y1)*(t - t1)/(t2 - t1)
      end
  end
  # ------------------------------------------------------------

  open(outname, "w") do io
    for i in 1:(nt+1)
      t = tint*(i-1)
      rhot = sol(t)

      # buena práctica numérica
      rhot = (rhot + rhot')/2
      trρ = real(tr(rhot))
      rhot ./= trρ

      # --- leer theta_opt(t) y construir G(t) y A(t) ---
      theta_deg = theta_deg_of_t(t)
      theta = theta_deg * (pi/180)                 # rad
      phi   = (theta_deg + 90.0) * (pi/180)        # rad

      Gen_t = Xop*cos(theta) + Pop*sin(theta)      # G(t)
      Aop_t = Xop*cos(phi)   + Pop*sin(phi)        # A(t)= cuadratura ortogonal

      # --- sensibilidad chi^{-2} ---
      expA  = tr(rhot*Aop_t)
      expA2 = tr(rhot*Aop_t*Aop_t)
      var   = real(expA2 - expA^2)

      comm  = tr(rhot*(Gen_t*Aop_t - Aop_t*Gen_t))
      num   = abs(comm)^2

      sensitivity = num/var

      # salida: t, chi^{-2}, theta_opt(deg)
      println(io, t, " ", round(real(sensitivity),digits=8), " ", round(theta_deg,digits=6))
    end
  end

  println("-------------   Go to file $(outname) to see: t  chi^-2  theta_opt(deg)   ----------------")
  return "done"
end
=#


#=
function optFisher(Nmax,Ham,rho0,jpar,jop,dop,dpar,dper,xop,pop,tmax,tint,acc)

  times = (0.0, tmax)

 f(u,p,t) = -im*((Ham+dpar*dop*cos(2*pi*t/dper))*u-u*(Ham+dpar*dop*cos(2*pi*t/dper))) + jpar[1]*(jop[1]*u*transpose(conj(jop[1])) - (1/2)*(transpose(conj(jop[1]))*jop[1]*u + u*transpose(conj(jop[1]))*jop[1]) ) +  jpar[2]*(jop[2]*u*transpose(conj(jop[2])) - (1/2)*(transpose(conj(jop[2]))*jop[2]*u + u*transpose(conj(jop[2]))*jop[2]) )

  prob = ODEProblem(f, rho0, times)
  sol  = solve(prob, abstol=acc, Tsit5(), alg_hints=[:stiff], dt=tint)

  nt = floor(Int, tmax/tint)

  # Barrido de θ: 0 a 90 grados (incluye ambos)
  thetas_deg = 0:1:90
  thetas_rad = (pi/180) .* collect(thetas_deg)

  epsilon = 1e-12

  outname = joinpath("output/qfi-thetas/open01", "qfiOPT-open01.dat")
  open(outname, "w") do io

    for it in 1:(nt+1)
      t = tint*(it-1)
      rhot = sol(t)

      eigval, eigvec = eigen(Hermitian(rhot))
      N = length(eigval)

      # Aquí guardamos el máximo en θ para este tiempo
      QFI_best = -Inf
      theta_best_deg = 0.0

      for (k, theta) in enumerate(thetas_rad)

        A = xop*cos(theta) + pop*sin(theta)
        A2 = A*A

        suma1 = 0.0
        suma2 = 0.0

        # Terminos diagonales
        for i in 1:N
          psii = eigvec[:, i]
          pis  = eigval[i]

          expA  = psii' * A  * psii
          expA2 = psii' * A2 * psii
          varA  = real(expA2 - expA^2)

          suma1 += pis * varA
        end

        # Terminos no diagonales
        for m in 1:N
          for n in 1:N
            if m != n
              pm = eigval[m]
              pn = eigval[n]
              denom = pm + pn

              if abs(denom) > epsilon
                psim = eigvec[:, m]
                psin = eigvec[:, n]
                Mmn  = psim' * A * psin
                term = (pm * pn / abs(denom)) * abs2(Mmn)
                suma2 += real(term)
              end
            end
          end
        end

        QFI = 4*suma1 - 8*suma2

        if real(QFI) > QFI_best
          QFI_best = real(QFI)
          theta_best_deg = thetas_deg[k]
        end
      end

      # Guardar: t, QFImax, theta_opt (en grados)
      println(io, t, " ", round(QFI_best, digits=8), " ", round(theta_best_deg, digits=4))
    end
  end

  println("-------------   Go to file $(outname) to see: t  QFI_max  theta_opt(deg)   ----------------")
  return "done"
end
=#



function wigner_from_rho0(Nmax, rho0, L, N, K, outfile::String=""; eps=1e-2,
    savefile=true,
    return_wigner=false)

    wlist = Float64[]
    wnlist = Float64[]

    F = eigen(Hermitian(rho0))
    evals = F.values
    evecs = F.vectors

    w = Float64[]
    wstates = []

    iflag = length(evals)

    while iflag >= 1 && real(evals[iflag]) > eps
        push!(w, real(evals[iflag]))
        println("Component: ", real(evals[iflag]))
        comp = evecs[:, iflag]
        compwf = wigner.focktowf(comp, L, N)
        push!(wstates, compwf)
        iflag -= 1
    end

    isempty(w) && error("No eigenvalues above eps threshold")
    
    #Calculate Wigner function
   
    ww = wigner.wigner_mix(
        w, wstates, L, N, K, outfile;
        savefile=savefile,
        return_wigner=return_wigner)

    
    #Return Wigner function directly
   
    if return_wigner
        return ww
    end

    #Export  Wigner negativity
  
    if savefile
        mkpath("outputQPT")
        open("outputQPT/wignerresults.dat", "w") do io
            println(
                io,
                trunc(ww[1], digits=6), " ",
                trunc(ww[2], digits=6)
            )
        end
    end
    
    push!(wlist, ww[1])
    push!(wnlist, ww[2])
    return wlist, wnlist
end


#=
function dinamicaRK_multiFid(Ham, rho0, rho2_1, rho2_2, jpar, jop, tmax, acc, filename)

    times = (0.0, tmax)

    function f(u, p, t)
        D = zero(u)
        for i in eachindex(jpar)
            Ji = jop[i]
            JdagJ = Ji' * Ji
            D += jpar[i] * (Ji*u*Ji' - 0.5*(JdagJ*u + u*JdagJ))
        end
        return -1im * (Ham*u - u*Ham) + D
    end

    ts = vcat(0.0, 10.0 .^ range(-4, log10(tmax), length=150))

    prob = ODEProblem(f, rho0, times)
    sol = solve(prob, Tsit5(); abstol = acc, reltol = acc, saveat = ts) #, maxiters = 10^8)

    rhob1 = sqrt(rho2_1)
    rhob2 = sqrt(rho2_2)

    open(filename, "w") do io
        println(io, "t Fss FGS")

        for i in eachindex(sol.u)
            t = sol.t[i]
            rhot = sol.u[i]

            rhot = 0.5 * (rhot + rhot')
            rhot = rhot / real(tr(rhot))

            fid1 = real(tr(sqrt(Hermitian(rhob1 * rhot * rhob1))))
            fid2 = real(tr(sqrt(Hermitian(rhob2 * rhot * rhob2))))

            println(io,
                round(t, digits=8), " ",
                round(fid1, digits=8), " ",
                round(fid2, digits=8))
        end
    end

    return nothing
end
=#

function dinamicaRK_multiFid(Ham, rho0, rho2_1, rho2_2, jpar, jop, tmax, acc, filename)

    tspan = (0.0, tmax)

    # Precalcular operadores que no cambian
    jdag = [J' for J in jop]
    jdagj = [J' * J for J in jop]

    # Buffers temporales para evitar crear matrices nuevas en cada evaluación
    tmp1 = similar(rho0)
    tmp2 = similar(rho0)

    function f!(du, u, p, t)

        # Parte Hamiltoniana: -i(Hρ - ρH)
        mul!(tmp1, Ham, u)   # tmp1 = Ham*u
        mul!(tmp2, u, Ham)   # tmp2 = u*Ham

        @. du = -1im * (tmp1 - tmp2)

        # Parte disipativa
        for i in eachindex(jpar)
            γ = jpar[i]
            J = jop[i]
            Jd = jdag[i]
            A = jdagj[i]

            # JρJ†
            mul!(tmp1, J, u)       # tmp1 = J*u
            mul!(tmp2, tmp1, Jd)   # tmp2 = J*u*J†

            @. du += γ * tmp2

            # -1/2 (J†J ρ + ρ J†J)
            mul!(tmp1, A, u)       # tmp1 = A*u
            mul!(tmp2, u, A)       # tmp2 = u*A

            @. du += -0.5 * γ * (tmp1 + tmp2)
        end

        return nothing
    end

    ts = vcat(0.0, 10.0 .^ range(-4, log10(tmax), length=150))

    prob = ODEProblem(f!, rho0, tspan)

    #sol = solve(prob, Tsit5(); abstol = acc, reltol = acc, saveat = ts, save_everystep = false) #, maxiters = 10^8)
    sol = solve(prob, Tsit5(); abstol = acc, reltol = acc, saveat = ts, save_everystep = false, maxiters = 10^8)

    rhob1 = sqrt(rho2_1)
    rhob2 = sqrt(rho2_2)

    open(filename, "w") do io
        println(io, "t Fss FGS")

        for i in eachindex(sol.u)
            t = sol.t[i]
            rhot = sol.u[i]

            rhot = 0.5 * (rhot + rhot')
            rhot = rhot / real(tr(rhot))

            fid1 = real(tr(sqrt(Hermitian(rhob1 * rhot * rhob1))))
            fid2 = real(tr(sqrt(Hermitian(rhob2 * rhot * rhob2))))

            println(io,
                round(t, digits=8), " ",
                round(fid1, digits=8), " ",
                round(fid2, digits=8))
        end
    end

    return nothing
end


#=
function rho_at_time(Ham, rho0, jpar, jop, tt; acc=1e-8, method=Tsit5())
    times = (0.0, tt)

    function f(u, p, t)
        D = zero(u)
        for i in eachindex(jpar)
            Ji = jop[i]
            JdagJ = Ji' * Ji
            D += jpar[i] * (Ji*u*Ji' - 0.5*(JdagJ*u + u*JdagJ))
        end
        return -1im * (Ham*u - u*Ham) + D
    end

    prob = ODEProblem(f, rho0, times)

    # opción 1: guardar solo el tiempo final
    sol = solve(prob, method; abstol=acc, reltol=acc, saveat=[tt])

    rhot = sol.u[end]

    # limpieza numérica
    rhot = 0.5 * (rhot + rhot')
    rhot = rhot / real(tr(rhot))

    return rhot
end
=#



function rho_at_time(Ham, rho0, jpar, jop, tt; acc=1e-8, method=Tsit5())

    tspan = (0.0, tt)

    # Precalcular operadores que no cambian
    jdag  = [J' for J in jop]
    jdagj = [J' * J for J in jop]

    # Buffers temporales
    tmp1 = similar(rho0)
    tmp2 = similar(rho0)

    function f!(du, u, p, t)

        # Parte Hamiltoniana: -i(Hρ - ρH)
        mul!(tmp1, Ham, u)   # tmp1 = Hρ
        mul!(tmp2, u, Ham)   # tmp2 = ρH

        @. du = -1im * (tmp1 - tmp2)

        # Parte disipativa
        for i in eachindex(jpar)

            γ  = jpar[i]
            J  = jop[i]
            Jd = jdag[i]
            A  = jdagj[i]

            # JρJ†
            mul!(tmp1, J, u)       # tmp1 = Jρ
            mul!(tmp2, tmp1, Jd)   # tmp2 = JρJ†

            @. du += γ * tmp2

            # -1/2 J†J ρ
            mul!(tmp1, A, u)       # tmp1 = Aρ

            # -1/2 ρ J†J
            mul!(tmp2, u, A)       # tmp2 = ρA

            @. du += -0.5 * γ * (tmp1 + tmp2)
        end

        return nothing
    end

    prob = ODEProblem(f!, rho0, tspan)

    sol = solve(prob,method;abstol = acc,reltol = acc,saveat = [tt],save_everystep = false
    )

    rhot = sol.u[end]

    # Limpieza numérica
    rhot = 0.5 * (rhot + rhot')
    rhot = rhot / real(tr(rhot))

    return rhot
end



function dinamicaRK(Ham, rho0, rho2, jpar, jop, tmax, acc, filename)
    times = (0.0, tmax)

    function f(u, p, t)
        D = zero(u)
        for i in 1:length(jpar)
            Ji = jop[i]
            JdagJ = adjoint(Ji) * Ji
            D += jpar[i] * (Ji*u*adjoint(Ji) - 0.5*(JdagJ*u + u*JdagJ))
        end
        return -1im*(Ham*u - u*Ham) + D
    end

    # tiempos logarítmicos
    ts = vcat(0.0, 10.0 .^ range(-4, log10(tmax), length=150))

    prob = ODEProblem(f, rho0, times)
    sol = solve(prob, Tsit5(); abstol = acc, reltol = acc, saveat = ts) #, maxiters = 10^8)

    rhob = sqrt(rho2)

    open(filename, "w") do io
        for i in eachindex(sol.u)
            t = sol.t[i]
            rhot = sol.u[i]
            fidinst = tr(sqrt(rhob * rhot * rhob))
            println(io, t, " ", round(real(fidinst), digits=8))
        end
    end

    return nothing
end




function wigneropen_t(Nmax,Ham,rho0,time,L,N,K,jpar,jop,dpar,dop,dper,acc,string)
  times=(0.0,time[length(time)])
  tint=0.01
  f(u,p,t) = -im*((Ham+dpar*dop*cos(2*pi*t/dper))*u-u*(Ham+dpar*dop*cos(2*pi*t/dper))) + jpar[1]*(jop[1]*u*transpose(conj(jop[1])) - (1/2)*(transpose(conj(jop[1]))*jop[1]*u + u*transpose(conj(jop[1]))*jop[1]) ) +  jpar[2]*(jop[2]*u*transpose(conj(jop[2])) - (1/2)*(transpose(conj(jop[2]))*jop[2]*u + u*transpose(conj(jop[2]))*jop[2]) ) 
  prob = ODEProblem(f,rho0,times)
  sol = solve(prob,abstol = acc,Tsit5(),alg_hints = [:stiff],dt=tint)
  wlist=[]
  wnlist=[]
  open("outputDQPT/WF/closed/wignerresults.dat","w") do io
  for k in 1:length(time)
  println("Calculating Wigner function at time:",time[k])
  rhot = sol(time[k])
  #rhot = exp(-im*Ham*time[k])*rho0*exp(im*Ham*time[k])
  evals=eigvals(rhot)
  evecs=eigvecs(rhot)
  eps = 0.01
  iflag = length(evals)
  w=[]
  wstates=[]
  while real(evals[iflag])>eps
    append!(w,real(evals[iflag]))
    println("component: ",real(evals[iflag]))
    comp = [evecs[i,iflag] for i in 1:(Nmax+1)]
    compwf = wigner.focktowf(comp,L,N)
    append!(wstates,[compwf])
    iflag=iflag-1
  end
  ww=wigner.wigner_mix(w,wstates,L,N,K,string[k])
  println(io,time[k]," ",trunc(ww[1],digits=6)," ", trunc(ww[2],digits=6))
  append!(wlist,ww[1])
  append!(wnlist,ww[2])
  end
  end
  return "done"
end


function expectation2modes(op,Ham,rho0,jpar,jop,tmax,tmsp)
  times=(0.0,tmax)
  f(u,p,t) = -im*(Ham*u-u*Ham) + jpar[1]*(jop[1]*u*transpose(conj(jop[1])) - (1/2)*(transpose(conj(jop[1]))*jop[1]*u + u*transpose(conj(jop[1]))*jop[1]) ) +  jpar[2]*(jop[2]*u*transpose(conj(jop[2])) - (1/2)*(transpose(conj(jop[2]))*jop[2]*u + u*transpose(conj(jop[2]))*jop[2]) ) 
 prob = ODEProblem(f,rho0,times)
 sol = solve(prob)
 tint=0.05
 nt = floor(Int, tmax/tint)
 surprob = []
 open("output/expectation.dat","w") do io
 for i in 1:(nt+1)
   rhot = sol(tint*(i-1))
   expinst = tr(rhot*op)
   println(io,tint*(i-1)," ", round(real(expinst),sigdigits=8))
 end
 end
   rhot = sol(tmsp)
   expinst = tr(rhot*op)
   println("Nb at the time period: ",expinst)
   rhot = sol(tmax)
   expinst = tr(rhot*op)
   println("Nb asymptotic value: ",expinst)
  return "done"
end

function survivalamplitude(N,Ham,psi0,tm,tint)
    psi0a = transpose(conj(psi0))
    time = [i for i in 0:tint:tm]
    open("../output/survivalamplitudetest.dat","w") do io
    for ti in time
        psit = exp(-im*ti*Ham)*psi0
        sa = psi0a*psit
        println(io,ti," ", round(real(sa[1]),digits=8)," ",round(imag(sa[1]),digits=8))
   end
   end
end


function sparse_identity(n::Int)
    spdiagm(0 => ones(ComplexF64, n))
end

function Lindbladian_sparse(Ham, jpar, jop)
    H = sparse(ComplexF64.(Ham))
    N = size(H,1)
    Id = sparse_identity(N)
    unitary = -1im * (kron(Id, H) - kron(transpose(H), Id))
    dissipative = spzeros(ComplexF64, N^2, N^2)

    for k in eachindex(jpar)
        C = sparse(ComplexF64.(jop[k]))
        CdC = adjoint(C) * C
        dissipative += ComplexF64(jpar[k]) * (
            kron(conj(C), C) -
            0.5 * kron(Id, CdC) -
            0.5 * kron(transpose(CdC), Id)
        )
    end

    return sparse(unitary + dissipative)
end


function steadystate_sparse(Ham, L; tol=1e-8, maxiter=20000, ncv=40)
    N = size(Ham, 1)
    vals, vecs = eigs(L; nev=1, ncv=ncv, which=:LR, tol=tol, maxiter=maxiter)
    rho_vec = vecs[:, 1]
    rho = reshape(rho_vec, N, N)
    rho = 0.5 * (rho + rho')
    rho ./= tr(rho)

    return rho
end


function steadystate_linear(Ham, L)
    N = size(Ham, 1)
    N2 = N^2

    # fila que implementa tr(rho)=1
    tr_row = spzeros(ComplexF64, 1, N2)
    for i in 1:N
        tr_row[1, i + (i-1)*N] = 1.0 + 0im
    end

    # lado derecho
    b = zeros(ComplexF64, N2)
    b[1] = 1.0 + 0im

    # construir matriz aumentada:
    # usamos todas las filas excepto la primera de L,
    # y ponemos la condición de traza como primera fila
    rows = Int[]
    cols = Int[]
    vals = ComplexF64[]

    # 1) primera fila = tr_row
    Itr, Jtr, Vtr = findnz(tr_row)
    append!(rows, Itr)
    append!(cols, Jtr)
    append!(vals, Vtr)

    # 2) filas 2:N2 tomadas de L
    IL, JL, VL = findnz(L)
    for k in eachindex(VL)
        i = IL[k]
        if i != 1
            push!(rows, i)
            push!(cols, JL[k])
            push!(vals, VL[k])
        end
    end

    A = sparse(rows, cols, vals, N2, N2)

    rho_vec = A \ b
    rho = reshape(rho_vec, N, N)

    # hermitizar por residuos numéricos
    rho = 0.5 * (rho + rho')

    # renormalizar por seguridad
    rho ./= tr(rho)

    return rho
end


function rho_trajectory(Ham, rho0, jpar, jop, tf, dt; acc=1e-8, method=Tsit5())
    timespan = (0.0, tf)

    function f(u, p, t)
        D = zero(u)
        for i in eachindex(jpar)
            Ji = jop[i]
            JdagJ = Ji' * Ji
            D += jpar[i] * (Ji*u*Ji' - 0.5*(JdagJ*u + u*JdagJ))
        end
        return -1im * (Ham*u - u*Ham) + D
    end

    prob = ODEProblem(f, rho0, timespan)
    save_times = collect(0.0:dt:tf)

    sol = solve(prob, method; abstol=acc, reltol=acc, saveat=save_times)

    rhos = Matrix{ComplexF64}[]
    for rhot in sol.u
        rho_clean = 0.5 * (rhot + rhot')
        rho_clean = rho_clean / real(tr(rho_clean))
        push!(rhos, rho_clean)
    end

    return save_times, rhos
end

#=
function wigner_from_trajectory(Nmax, rhos, times, L, N, K;
    eps=1e-2, outdir="output6/WF")

    mkpath(outdir)

    wlist  = Float64[]
    wnlist = Float64[]

    results_file = joinpath(outdir, "wignerresults.dat")

    open(results_file, "w") do io
        println(io, "# t   w1   w2")

        for (k, rhot) in enumerate(rhos)
            outfile = joinpath(outdir, "wignerfunction$(k-1)_out.dat")
            w, wn = wigner_from_rho0(Nmax, rhot, L, N, K, outfile; eps=eps)

            push!(wlist, w[1])
            push!(wnlist, wn[1])

            println(io, times[k], " ", trunc(w[1], digits=6), " ", trunc(wn[1], digits=6))
        end
    end

    return wlist, wnlist
end
=#

function wigner_from_trajectory(Nmax, rhos, times, L, N, K;
    eps=1e-2, outdir="output6/WF",
    tmin=0.0, tmax=Inf)

    mkpath(outdir)

    wlist  = Float64[]
    wnlist = Float64[]

    results_file = joinpath(outdir, "wignerresults.dat")

    open(results_file, "w") do io
        println(io, "# t   w1   w2")

        for (k, rhot) in enumerate(rhos)

            t = times[k]

            if tmin <= t <= tmax
                outfile = joinpath(outdir, "wignerfunction$(k-1)_out.dat")

                w, wn = wigner_from_rho0(Nmax, rhot, L, N, K, outfile; eps=eps)

                push!(wlist, w[1])
                push!(wnlist, wn[1])

                println(io, t, " ", trunc(w[1], digits=6), " ", trunc(wn[1], digits=6))
            end
        end
    end

    return wlist, wnlist
end

function rho_trajectory_saveat(Ham, rho0, jpar, jop, save_times; acc=1e-8, method=Tsit5())

    tf = maximum(save_times)
    timespan = (0.0, tf)

    function f(u, p, t)
        D = zero(u)

        for i in eachindex(jpar)
            Ji = jop[i]
            JdagJ = Ji' * Ji

            D += jpar[i] * (
                Ji * u * Ji' -
                0.5 * (JdagJ * u + u * JdagJ)
            )
        end

        return -1im * (Ham * u - u * Ham) + D
    end

    prob = ODEProblem(f, rho0, timespan)

    sol = solve(
        prob,
        method;
        abstol=acc,
        reltol=acc,
        saveat=save_times
    )

    rhos = Matrix{ComplexF64}[]

    for rhot in sol.u
        rho_clean = 0.5 * (rhot + rhot')
        rho_clean = rho_clean / real(tr(rho_clean))
        push!(rhos, rho_clean)
    end

    return sol.t, rhos
end


function relative_wigner_negativity(W0, Wt, dA; prefactor=1.0)

    # Check that both Wigner functions have the same size
    if length(W0) != length(Wt)
        error("Wigner grids do not match")
    end

    # Initialize the four contributions
    ipp = 0.0
    ipm = 0.0
    imp = 0.0
    imm = 0.0

    # Calculate the four contributions
    for i in 1:length(W0)
        w0 = W0[i]
        wt = Wt[i]
        product = w0 * wt

        if w0 >= 0.0 && wt >= 0.0
            ipp = ipp + product

        elseif w0 >= 0.0 && wt < 0.0
            ipm = ipm - product

        elseif w0 < 0.0 && wt >= 0.0
            imp = imp - product

        else
            imm = imm + product

        end

    end

    # Phase-space integration
    factor = prefactor * dA
    ipp = ipp * factor
    ipm = ipm * factor
    imp = imp * factor
    imm = imm * factor

    # Positive and negative contributions
    ip = ipp + imm
    im = ipm + imp

    # Calculate the ratio
    if ip == 0.0
        ratio = NaN

    else
        ratio = im / ip

    end

    # Calculate the relative Wigner negativity
    if ip == 0.0
        gamma = NaN

    elseif ratio >= 1.0
        gamma = Inf

    else
        gamma = -log(1.0 - ratio)

    end

    return ip, im, ratio, gamma, ipp, ipm, imp, imm

end


function relative_wigner_negativity_from_trajectory(Nmax, rhos, times, L, N, K;
    eps=1e-16,
    outdir="outputDQPT/WF",
    filename="relative_wigner_negativity.dat",
    tmin=0.0,
    tmax=Inf,
    prefactor=1.0,
    dA=(2*L/N)^2
)
    
    # Check trajectory dimensions
    if length(rhos) != length(times)
        error("The number of density matrices and times must be equal")
    end

    # Check that the trajectory is not empty
    if length(rhos) == 0
        error("Empty trajectory")
    end

    # Check that the initial time is zero
    if abs(times[1]) > 1e-12
        error("Trajectory must start at t=0")
    end

    mkpath(outdir)
    
    # Select time interval
    indices = findall(t -> tmin <= t <= tmax, times)
    total_steps = length(indices)
    isempty(indices) && error("No times in selected interval")

    
    #Calculate initial Wigner function
    println("==============================================")
    println("Calculating initial Wigner function...")
    println("==============================================")

    W0 = wigner_from_rho0(Nmax,rhos[1],L,N,K,"";eps=eps,savefile=false,return_wigner=true)
    println("Initial Wigner function calculated")
    println("Number of points: ", length(W0))
    println("Integration element: ", dA)

    #Output file
        results_file = joinpath(outdir, filename)

   
    #Time-dependent calculation
    
    open(results_file, "w") do io
        println(io,"#index t Iplus Iminus Iminus/Iplus Gamma I++ I+- I-+ I--")

        for (step, k) in enumerate(indices)
            t = times[k]
            println("==============================================")
            println("Time: ", t)
            println("Step: ", step, "/", total_steps)

            
            # Calculate Wigner function at time t
            Wt = if k == 1
                W0

            else
                wigner_from_rho0(Nmax,rhos[k],L,N,K,"";eps=eps,savefile=false,return_wigner=true)

            end

           
            # Calculate relative Wigner negativity
            ip, im, ratio, gamma, ipp, ipm, imp, imm =relative_wigner_negativity(W0,Wt,dA;prefactor=prefactor)

            # Export results

            println(io,k-1, " ",t, " ",ip, " ",im, " ",ratio, " ",gamma, " ",ipp, " ",ipm, " ",imp, " ",imm)
            flush(io)

            # Display progress
            progress = round(100 * step / total_steps;digits=2)
            println("I++     = ", ipp)
            println("I+-     = ", ipm)
            println("I-+     = ", imp)
            println("I--     = ", imm)
            println("Iplus   = ", ip)
            println("Iminus  = ", im)
            println("Ratio   = ", ratio)
            println("Gamma   = ", gamma)
            println("Progress: ", progress, "%")
        end
    end

    println("==============================================")
    println("Calculation completed.")
    println("Results saved in: ", results_file)
    println("==============================================")
    return results_file
end

end
