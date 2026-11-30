module plotwigner

using Plots
using Printf

export plot_combined, read_wigner_observables

# ===================== Leer Wigner =====================
function readdata(filename::String)
    x = Float64[]
    p = Float64[]
    Q = Float64[]

    open(filename) do f
        for line in eachline(f)
            ssplited = split(line)
            push!(x, parse(Float64, ssplited[1]))
            push!(p, parse(Float64, ssplited[2]))
            push!(Q, parse(Float64, ssplited[3]))
        end
    end

    return x, p, Q
end


# ===================== Leer observables =====================
function read_wigner_observables(filename::String)
    obs = Dict{Float64, Tuple{Float64, Float64}}()

    open(filename) do f
        for line in eachline(f)

            # Ignorar líneas vacías
            if isempty(strip(line))
                continue
            end

            ssplited = split(line)

            # Ignorar encabezados o comentarios
            if startswith(strip(line), "#")
                continue
            end

            # Intentar leer la primera columna como número
            t = tryparse(Float64, ssplited[1])

            # Si no se puede leer, seguramente es encabezado
            if t === nothing
                continue
            end

            # Verificar que existan al menos 16 columnas
            if length(ssplited) < 16
                println("Warning: línea con menos de 16 columnas:")
                println(line)
                continue
            end

            xmin = parse(Float64, ssplited[21])
            pmin = parse(Float64, ssplited[22])

            t_key = round(t, digits=6)

            obs[t_key] = (xmin, pmin)
        end
    end

    return obs
end


# ===================== Graficar Wigner + punto Wmin =====================
function plot_combined(
    input_name::String,
    Delta::Float64,
    k::Float64,
    e1::Float64,
    output_name::String,
    title::String,
    obs::Dict{Float64, Tuple{Float64, Float64}},
    t_value::Float64
)

    # Leer datos Wigner
    x, p, w = readdata(input_name)

    nn = floor(Int, sqrt(length(x)))

    ww = reshape(w, (nn, nn))

    x_vals = unique(x)
    p_vals = unique(p)

    # Función clásica, si luego quieres activar contorno
    f(x, y) = -Delta/2 * (x^2 + y^2) +
              1/4 * (x^2 + y^2)^2 -
              e1 * (x^2 - y^2)

    # Heatmap
    heatmap(
        x_vals,
        p_vals,
        ww,
        color = :bwr,
        clims = (-0.1, 0.1),
        aspect_ratio = 1,
        xlims = (-2.0, 2.0),
        ylims = (-2.0, 2.0),
        framestyle = :box,
        title = title,
        xlabel = "x",
        ylabel = "p",
        legend = false
    )

    # Buscar punto del mínimo Wmin
    t_key = round(t_value, digits=6)

    if haskey(obs, t_key)
        xmin, pmin = obs[t_key]

        scatter!(
            [xmin],
            [pmin],
            markercolor = :black,
            markerstrokecolor = :black,
            markersize = 5
        )
    else
        println("Warning: no se encontró t = ", t_value, " en wigner_observables.dat")
    end

    # Si quieres activar la trayectoria clásica:
    # contour!(x_vals, p_vals, f, levels=[0], linewidth=2, color=:green)

    savefig(output_name)
    println("Plot saved to ", output_name)
end

end

using .plotwigner
using Printf

Delta = -1.0
k = 0.1
e1 = 0.835

dir = "/home/gustavo/Escritorio/OpenDynamics/src/output/last/qpt/Dynamics/k=0.1/epsilon2=6.0/"

obs_file = string(dir, "/wigner_observables-secondFr.dat")
obs = plotwigner.read_wigner_observables(obs_file)

for i in 0:1:1001

    input_file = string(dir, "/wignerfunction", i, "_out.dat")
    output_combined = string(dir, "/SS/WF=", i, ".png")

    t_value = round(i * 0.1, digits=2)
    title = "t = $t_value"

    plotwigner.plot_combined(
        input_file,
        Delta,
        k,
        e1,
        output_combined,
        title,
        obs,
        t_value
    )

end