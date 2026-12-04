println("OPTIMIERTE STEUERUNG EINES ROBOTERS: Programmstart")

println("Abhängigkeiten werden geladen...")
using JuMP, Ipopt
using NLsolve
using Plots
using FFMPEG_jll
using Luxor

include("lagrange.jl")

println("Bewegungsgleichungen aufgestellt. Bedingungen werden Optimizer übergeben...")

# Parameter eintragen
a_x_val    = 39.75e-3
a_z_val    = 57.62e-3
L_val     = 182e-3
l_val     = 200e-3
l_C_val   = 110.00e-3
m_1_val   = 0.04969528
m_2_val   = 0.13610617
m_3_val   = 0.04495043
m_4_val   = 0.15093197
g_val     = 9.81
b_x_val = 8.62e-3
b_z_val = 33.92e-3
d_x_val = 18.02e-3
d_z_val = 36.39e-3
l_S1_val = 92.62e-3
l_S3_val = 91e-3
l_S4x_val = 50e-3
l_S4z_val = 40e-3
J_1_val = 0.00020301
J_2_val = 0.00040921
J_3_val = 0.00013499
k_val = 100
l_0_val = -0.05

#TODO: Überprüfen, ob Vorzeichen stimmen
#Konstanten für Schwerpunkt-/Gelenkkoordinaten
d_val = sqrt(d_x_val^2 + d_z_val^2)
gam_D_val = atan(d_x_val/d_z_val)
b_val = sqrt(b_x_val^2 + b_z_val^2)
gam_B_val = atan(b_x_val/b_z_val)
l_F_val = sqrt(l_val^2 + d_x_val^2)
gam_F_val = -atan(d_x_val/l_val)
l_S2_val = sqrt((+13.78e-3)^2 + (42.2e-3)^2)
gam_S2_val = atan(13.78e-3/42.2e-3)


# Konstanten bestimmen
#TODO: Vollständigkeit überprüfen
const_map = Dict(
    a_x => a_x_val,
    a_z => a_z_val,
    L => L_val,
    l => l_val,
    l_C => l_C_val,
    m_1 => m_1_val,
    m_2 => m_2_val,
    m_3 => m_3_val,
    m_4 => m_4_val,
    g => g_val,
    l_S1 => l_S1_val,
    l_S2 => l_S2_val,
    l_S3 => l_S3_val,
    l_S4x => l_S4x_val,
    l_S4z => l_S4z_val,
    J_1 => J_1_val,
    J_2 => J_2_val,
    J_3 => J_3_val,
    k => k_val,
    l_0 => l_0_val,
    d => d_val,
    gam_D => gam_D_val,
    b => b_val,
    gam_B => gam_B_val,
    l_F => l_F_val,
    gam_F => gam_F_val,
    gam_S2 => gam_S2_val
)

#konstanten einsetzen in Gleichungen
M_q_num             = substitute.(M_q, (const_map,))
f_vektor_num        = substitute.(f_vektor, (const_map,))
Q_ZB_num            = substitute.(Q_ZB, (const_map,))
Q_ZF_num            = substitute.(Q_ZF_mit_Fnorm, (const_map,))
g_flug_x_num        = substitute(g_flug[1], const_map)
g_flug_z_num        = substitute(g_flug[2], const_map)
g_kontakt_boden_num = substitute(g_kontakt[3], const_map)
F_N_num             = substitute(F_N, const_map)

# Funktionen kompilieren
M_func, _             = Symbolics.build_function(M_q_num, [q; qP], expression = Val{false})
f_func, _             = Symbolics.build_function(f_vektor_num, [q; qP; M], expression = Val{false})
g_flug_x_func         = Symbolics.build_function(g_flug_x_num, q, expression = Val{false})
g_flug_z_func         = Symbolics.build_function(g_flug_z_num, q, expression = Val{false})
g_kontakt_boden_func  = Symbolics.build_function(g_kontakt_boden_num, q, expression = Val{false})
F_N_func              = Symbolics.build_function(F_N_num, [q; qP; qPP], expression = Val{false})


#Bewegungsgleichung umgestellt auf linke Seite - rechte Seite = Residuum =!= 0 (Nebenbedingung für optimizer)
res_flug_expr    = [sum(M_q_num[i, j] * qPP[j] for j in 1:4) - (f_vektor_num[i] + Q_ZB_num[i])                for i in 1:4]
res_kontakt_expr = [sum(M_q_num[i, j] * qPP[j] for j in 1:4) - (f_vektor_num[i] + Q_ZB_num[i] + Q_ZF_num[i]) for i in 1:4]

#Bewegungsgleichungen("Equations of Motion - EOM") kompilieren
eom_flug_1    = Symbolics.build_function(res_flug_expr[1],    [q; qP; qPP; M; F_Bx; F_Bz], expression = Val{false})
eom_flug_2    = Symbolics.build_function(res_flug_expr[2],    [q; qP; qPP; M; F_Bx; F_Bz], expression = Val{false})
eom_flug_3    = Symbolics.build_function(res_flug_expr[3],    [q; qP; qPP; M; F_Bx; F_Bz], expression = Val{false})
eom_flug_4    = Symbolics.build_function(res_flug_expr[4],    [q; qP; qPP; M; F_Bx; F_Bz], expression = Val{false})

eom_kontakt_1 = Symbolics.build_function(res_kontakt_expr[1], [q; qP; qPP; M; F_Bx; F_Bz; F_norm_var], expression = Val{false})
eom_kontakt_2 = Symbolics.build_function(res_kontakt_expr[2], [q; qP; qPP; M; F_Bx; F_Bz; F_norm_var], expression = Val{false})
eom_kontakt_3 = Symbolics.build_function(res_kontakt_expr[3], [q; qP; qPP; M; F_Bx; F_Bz; F_norm_var], expression = Val{false})
eom_kontakt_4 = Symbolics.build_function(res_kontakt_expr[4], [q; qP; qPP; M; F_Bx; F_Bz; F_norm_var], expression = Val{false})

#Ipopt-Modell bauen
model = Model(Ipopt.Optimizer)
set_attribute(model, "max_iter", 500)

N = 100  # Anzahl Zeitschritte
dt = 0.1 # Zeitschrittgröße

#Variablen einführen für Optimizer
JuMP.@variable(model, q[1:4, 1:N])
JuMP.@variable(model, qP[1:4, 1:N])
JuMP.@variable(model, M[1:N])
JuMP.@variable(model, F_Bx[1:N])
JuMP.@variable(model, F_Bz[1:N])
JuMP.@variable(model, F_norm[1:N])


#Bewegungsgleichungen dem Optimizer registrieren
register(model, :eom_flug_reg_1,    15, eom_flug_1;    autodiff = true)
register(model, :eom_flug_reg_2,    15, eom_flug_2;    autodiff = true)
register(model, :eom_flug_reg_3,    15, eom_flug_3;    autodiff = true)
register(model, :eom_flug_reg_4,    15, eom_flug_4;    autodiff = true)

register(model, :eom_kontakt_reg_1, 16, eom_kontakt_1; autodiff = true)
register(model, :eom_kontakt_reg_2, 16, eom_kontakt_2; autodiff = true)
register(model, :eom_kontakt_reg_3, 16, eom_kontakt_3; autodiff = true)
register(model, :eom_kontakt_reg_4, 16, eom_kontakt_4; autodiff = true)

#q an qPunkt koppeln für alle Zeitschritte
for k in 1:(N-1), i in 1:4
    @constraint(model, q[i, k+1] - q[i, k] == 0.5 * dt * (qP[i, k] + qP[i, k+1]))
end

#Festen Abflugzeitpunkt festlegen
abflug_zeit = 3.0 #sekunden
k_abflug = Int(abflug_zeit / dt) #Iterationsschritt, bei dem der Abflug geschieht


#Bewegunsgleichungen als Nebenbedingungen einführen
for k in 2:(N-1)
    qPP1 = (q[1,k+1] - 2*q[1,k] + q[1,k-1]) / (dt^2)
    qPP2 = (q[2,k+1] - 2*q[2,k] + q[2,k-1]) / (dt^2)
    qPP3 = (q[3,k+1] - 2*q[3,k] + q[3,k-1]) / (dt^2)
    qPP4 = (q[4,k+1] - 2*q[4,k] + q[4,k-1]) / (dt^2)

    if k <= k_abflug
        @NLconstraint(model, eom_kontakt_reg_1(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP1, qPP2, qPP3, qPP4, M[k], F_Bx[k], F_Bz[k], F_norm[k]) == 0)
        @NLconstraint(model, eom_kontakt_reg_2(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP1, qPP2, qPP3, qPP4, M[k], F_Bx[k], F_Bz[k], F_norm[k]) == 0)
        @NLconstraint(model, eom_kontakt_reg_3(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP1, qPP2, qPP3, qPP4, M[k], F_Bx[k], F_Bz[k], F_norm[k]) == 0)
        @NLconstraint(model, eom_kontakt_reg_4(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP1, qPP2, qPP3, qPP4, M[k], F_Bx[k], F_Bz[k], F_norm[k]) == 0)
    else
        @NLconstraint(model, eom_flug_reg_1(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP1, qPP2, qPP3, qPP4, M[k], F_Bx[k], F_Bz[k]) == 0)
        @NLconstraint(model, eom_flug_reg_2(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP1, qPP2, qPP3, qPP4, M[k], F_Bx[k], F_Bz[k]) == 0)
        @NLconstraint(model, eom_flug_reg_3(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP1, qPP2, qPP3, qPP4, M[k], F_Bx[k], F_Bz[k]) == 0)
        @NLconstraint(model, eom_flug_reg_4(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP1, qPP2, qPP3, qPP4, M[k], F_Bx[k], F_Bz[k]) == 0)
    end
end

#andere Funktionen in JuMP registrieren
register(model, :g_flug_x_reg, 4, g_flug_x_func; autodiff = true)
register(model, :g_flug_z_reg, 4, g_flug_z_func; autodiff = true)
register(model, :g_kontakt_reg, 4, g_kontakt_boden_func; autodiff = true)
register(model, :F_N_reg, 12, F_N_func; autodiff = true)


#geometrische Nebenbedingungen
for k in 1:N
    # Gelenk B immer geschlossen
    @NLconstraint(model, g_flug_x_reg(q[1,k], q[2,k], q[3,k], q[4,k]) == 0)
    @NLconstraint(model, g_flug_z_reg(q[1,k], q[2,k], q[3,k], q[4,k]) == 0)
end
for k in 1:k_abflug
    #Fuß am Boden bis zum Abflug-Zeitpunkt
    @NLconstraint(model, g_kontakt_reg(q[1,k], q[2,k], q[3,k], q[4,k]) == 0)
end

#F_norm[1] = (m_1+m_2+m_3+m_4) * g_val
for k in 2:(N-1)
    if k <= k_abflug #Kontaktphase
        @NLconstraint(model, F_norm[k] >= 0)
        #=
        #muss nicht definiert werden, F_norm wird schon über Zwangsbedingungen hergeleitet vom Optimizer
        @NLconstraint(model, F_norm[k] == F_N_reg(
            q[1,k], q[2,k], q[3,k], q[4,k],
            qP[1,k], qP[2,k], qP[3,k], qP[4,k],
            # qPP[1...4] näherungsweise eingesetzt:
            (q[1,k+1] - 2*q[1,k] + q[1,k-1]) / (dt^2),
            (q[2,k+1] - 2*q[2,k] + q[2,k-1]) / (dt^2),
            (q[3,k+1] - 2*q[3,k] + q[3,k-1]) / (dt^2),
            (q[4,k+1] - 2*q[4,k] + q[4,k-1]) / (dt^2)
        ))
        =#
    else #Flugphase
        @constraint(model, F_norm[k] == 0)
    end
end
#zum Abflugzeitpunkt ist die Kraft dann genau 0 → Roboter steuert auf diesen Absprungzeitpunkt hin
@NLconstraint(model, F_norm[k_abflug] == 0)


#Drehmoment einschränken
M_max = 150.0
for k in 1:N
    set_lower_bound(M[k], -M_max)
    set_upper_bound(M[k], M_max)
end


println("Anfangswerte werden ausgerechnet...")
#Startwerte u.ä. übergeben
#erzwingt aus startwert phi (in p) andere startwerte z, b30, b20
function start_kinematik!(F, x, z_val)
    q_try = [x[1], z_val, x[2], x[3]]
    F[1] = g_flug_x_func(q_try)
    F[2] = g_flug_z_func(q_try)
    F[3] = g_kontakt_boden_func(q_try)
end

z_start = 0.3
sol = nlsolve((F, x) -> start_kinematik!(F, x, z_start), [-1.0, 1.0, 1.0])
@show sol.f_converged sol.x_converged sol.residual_norm
phi_start, b30_start, b20_start = sol.zero

#println("phi: ", phi_start, " z: ", z_start, " b30: ", b30_start, " b20: ", b20_start)
skala = 1000
skalieren(p::Point, s) = Point(p.x * s, p.y * s)

println("Bild der Ausgangslage wird erstellt...")
#Freezeframe vom Start

pfad_anfang = joinpath(@__DIR__, "Bilder", "anfang_skelett.png")
mkpath(dirname(pfad_anfang))
@png begin

    background("white")
    origin(Point(300, 480)) #ursprung, von dem aus gezeichnet wird
    scale(1, -1) #z-Achse spiegeln

    #Bodenlinie
    sethue("black")
    setline(4)
    line(Point(-250, 0), Point(250, 0), :stroke)

    #wichtige Punkte
    r_H = Point(0, z_start)
    r_K = Point(-l_val*sin(phi_start), z_start - l_val*cos(phi_start))
    r_D = Point(-l_val * sin(phi_start) + d_val * sin(b20_start + gam_D_val), z_start - l_val * cos(phi_start) + d_val * cos(b20_start + gam_D_val))
    r_F = Point(-l_val * sin(phi_start) - l_F_val * sin(b20_start + gam_F_val), z_start - l_val * cos(phi_start) - l_F_val * cos(b20_start + gam_F_val))
    r_B2 = Point(-l_val * sin(phi_start) - b_val * sin(b20_start + gam_B_val), z_start - l_val * cos(phi_start) - b_val * cos(b20_start + gam_B_val))
    r_B3 = Point(-a_x_val - L_val * sin(b30_start), z_start - a_z_val - L_val * cos(b30_start))
    r_A = Point(-a_x_val, z_start - a_z_val)

    #Punkte hochskalieren
    r_H = skalieren(r_H, skala)
    r_K = skalieren(r_K, skala)
    r_D = skalieren(r_D, skala)
    r_F = skalieren(r_F, skala)
    r_B2 = skalieren(r_B2, skala)
    r_B3 = skalieren(r_B3, skala)
    r_A = skalieren(r_A, skala)

    #Skelett malen
    setline(5)
    line(r_H, r_K, :stroke) #Stab 1
    line(r_A, r_B3, :stroke) #Stab 3
    #Wade als Dreieck zwischen Fuß, Spitze D und Gelenk B 
    line(r_B2, r_D, :stroke)
    line(r_B2, r_F, :stroke)
    line(r_F, r_D, :stroke)

    radius_gelenk = 8
    sethue("white")
    circle(r_H, radius_gelenk, :fill)
    circle(r_A, radius_gelenk, :fill)
    circle(r_B2, radius_gelenk, :fill)
    circle(r_B3, radius_gelenk, :fill)
    circle(r_K, radius_gelenk, :fill)

    setline(3)
    sethue("black")
    circle(r_H, radius_gelenk, :stroke)
    circle(r_A, radius_gelenk, :stroke)
    circle(r_B2, radius_gelenk, :stroke)
    circle(r_B3, radius_gelenk, :stroke)
    circle(r_K, radius_gelenk, :stroke)
    circle(r_D, radius_gelenk, :fill)
    circle(r_F, radius_gelenk, :fill)

    #Ecktpunkte des Torsos R/L - rechts/links, O/U - oben/unten
    distanz_torso = 16
    ecke_LO = Point(r_A.x - distanz_torso, r_H.y + distanz_torso)
    ecke_RO = Point(r_H.x + distanz_torso, r_H.y + distanz_torso)
    ecke_RU = Point(r_H.x + distanz_torso, r_A.y - distanz_torso)
    ecke_LU = Point(r_A.x - distanz_torso, r_A.y - distanz_torso)
    line(ecke_LO, ecke_RO, :stroke)
    line(ecke_RO, ecke_RU, :stroke)
    line(ecke_RU, ecke_LU, :stroke)
    line(ecke_LU, ecke_LO, :stroke)

end 600 600 pfad_anfang

println("Fertig! Siehe 'Bilder/anfang_skelett.png'")

#übergeben von schätzungswerten für den solver: Startwerte für jeden Zeitschritt + konst. Drehmoment
for k in 1:N
    set_start_value(q[1, k], phi_start) 
    set_start_value(q[2, k], z_start)
    set_start_value(q[3, k], b30_start)
    set_start_value(q[4, k], b20_start)
    set_start_value(M[k], 3.0)
end

#Startwerte für Koord. und Geschw. übergeben
@constraint(model, q[:, 1] == [phi_start, z_start, b30_start, b20_start])
@constraint(model, qP[:, 1] == zeros(4))


println("Optimizer startet...")
#Endwert: Sprunghöhe (muss noch wirklich ausgewählt werden)
ziel_hoehe = 2.0
JuMP.@variable(model, z_max)

# z_max steigt dann an, während z steigt und bleibt beim höchstwert wenn der roboter fällt
for k in 1:N
    @constraint(model, z_max >= q[2, k])
end
@constraint(model, z_max >= ziel_hoehe)

#Zielfunktion J: Energieminimierung
@objective(model, Min, sum(0.5 * (M[k]^2 + M[k+1]^2) * dt for k in 1:(N-1)))

optimize!(model)
#=
println("Termination status: ", termination_status(model))
report = primal_feasibility_report(model)
for (con, viol) in sort(collect(report), by = x -> -x[2])[1:min(8, length(report))]
    println("Verletzung = ", viol, "  |  ", con)
end
=#

#=
println("q[:, 2]  = ", value.(q[:, 2]))
println("qP[:, 2] = ", value.(qP[:, 2]))
println("M[2]     = ", value(M[2]))
println("F_Bx[2]  = ", value(F_Bx[2]))
println("F_Bz[2]  = ", value(F_Bz[2]))
println("F_norm[2]= ", value(F_norm[2]))
=#

status_optimizer = termination_status(model)
if status_optimizer == MOI.LOCALLY_SOLVED
    println("Optimierung erfolgreich!")
elseif status_optimizer == MOI.ALMOST_LOCALLY_SOLVED
    println("Optimierung erfolgreich mit leicht gelockerten Toleranzen. Ergebnisse prüfen.")
else
    println("Optimierung blieb ohne Erfolg. Ergebnisse nicht brauchbar.")
end

optimal_M = value.(M)
optimal_trajectory = value.(q)

t = 0:dt:(N-1)*dt


println("Verläufe geplottet...")
#Plotten: koordinaten
p1 = plot(t, optimal_trajectory[1, :], label="q₁ (phi)", lw=2)
plot!(p1, t, optimal_trajectory[2, :], label="q₂ (z)", lw=2)
plot!(p1, t, optimal_trajectory[3, :], label="q₃ (b30)", lw=2)
plot!(p1, t, optimal_trajectory[4, :], label="q₄ (b20)", lw=2)
vline!(p1, [abflug_zeit], label="Abflug", ls=:dash, color=:black)
ylabel!(p1, "Koordinaten [rad / m]")
title!(p1, "Optimale Trajektorie")

#Plotten: Drehmomentverlauf M
p2 = plot(t, optimal_M, label="M", lw=2, color=:crimson)
vline!(p2, [abflug_zeit], label="Abflug", ls=:dash, color=:black)
xlabel!(p2, "Zeit t [s]")
ylabel!(p2, "Drehmoment M [Nm]")
title!(p2, "Momentenverlauf")

# Beide Plots anzeigen
plt = plot(p1, p2, layout=(2, 1), size=(800, 600))
display(plt)


println("Video wird erstellt...")
#Videoausgabe
#TODO: Drehmoment anzeigen
n_frames = size(optimal_trajectory, 2)
frame_dir = joinpath(@__DIR__, "Bilder", "frames")
out_mp4   = joinpath(@__DIR__, "Bilder", "trajektorie.mp4")
mkpath(frame_dir)

for k in 1:n_frames
    phi_k, z_k, b30_k, b20_k = optimal_trajectory[:, k] # ggf. anpassen
    frame_pfad = joinpath(frame_dir, "frame_$(lpad(k, 4, '0')).png")

    Drawing(600, 600, frame_pfad)
        background("white")
        origin(Point(300, 480)) #ursprung, von dem aus gezeichnet wird
        scale(1, -1) #z-Achse spiegeln

        #Bodenlinie
        sethue("black")
        setline(4)
        line(Point(-250, 0), Point(250, 0), :stroke)

        #wichtige Punkte
        r_H_k = Point(0, z_k)
        r_K_k = Point(-l_val*sin(phi_k), z_k - l_val*cos(phi_k))
        r_D_k = Point(-l_val * sin(phi_k) + d_val * sin(b20_k + gam_D_val), z_k - l_val * cos(phi_k) + d_val * cos(b20_k + gam_D_val))
        r_F_k = Point(-l_val * sin(phi_k) - l_F_val * sin(b20_k + gam_F_val), z_k - l_val * cos(phi_k) - l_F_val * cos(b20_k + gam_F_val))
        r_B2_k = Point(-l_val * sin(phi_k) - b_val * sin(b20_k + gam_B_val), z_k - l_val * cos(phi_k) - b_val * cos(b20_k + gam_B_val))
        r_B3_k = Point(-a_x_val - L_val * sin(b30_k), z_k - a_z_val - L_val * cos(b30_k))
        r_A_k = Point(-a_x_val, z_k - a_z_val)

        #Punkte hochskalieren
        r_H_k = skalieren(r_H_k, skala)
        r_K_k = skalieren(r_K_k, skala)
        r_D_k = skalieren(r_D_k, skala)
        r_F_k = skalieren(r_F_k, skala)
        r_B2_k = skalieren(r_B2_k, skala)
        r_B3_k = skalieren(r_B3_k, skala)
        r_A_k = skalieren(r_A_k, skala)

        #Skelett malen
        setline(5)
        line(r_H_k, r_K_k, :stroke) #Stab 1
        line(r_A_k, r_B3_k, :stroke) #Stab 3
        #Wade als Dreieck zwischen Fuß, Spitze D und Gelenk B 
        line(r_B2_k, r_D_k, :stroke)
        line(r_B2_k, r_F_k, :stroke)
        line(r_F_k, r_D_k, :stroke)

        local radius_gelenk = 8
        sethue("white")
        circle(r_H_k, radius_gelenk, :fill)
        circle(r_A_k, radius_gelenk, :fill)
        circle(r_B2_k, radius_gelenk, :fill)
        circle(r_B3_k, radius_gelenk, :fill)
        circle(r_K_k, radius_gelenk, :fill)

        setline(3)
        sethue("black")
        circle(r_H_k, radius_gelenk, :stroke)
        circle(r_A_k, radius_gelenk, :stroke)
        circle(r_B2_k, radius_gelenk, :stroke)
        circle(r_B3_k,radius_gelenk, :stroke)
        circle(r_K_k, radius_gelenk, :stroke)
        circle(r_D_k, radius_gelenk, :fill)
        circle(r_F_k, radius_gelenk, :fill)

        #Ecktpunkte des Torsos R/L - rechts/links, O/U - oben/unten
        local distanz_torso = 16
        ecke_LO_k = Point(r_A_k.x - distanz_torso, r_H_k.y + distanz_torso)
        ecke_RO_k = Point(r_H_k.x + distanz_torso, r_H_k.y + distanz_torso)
        ecke_RU_k = Point(r_H_k.x + distanz_torso, r_A_k.y - distanz_torso)
        ecke_LU_k = Point(r_A_k.x - distanz_torso, r_A_k.y - distanz_torso)
        line(ecke_LO_k, ecke_RO_k, :stroke)
        line(ecke_RO_k, ecke_RU_k, :stroke)
        line(ecke_RU_k, ecke_LU_k, :stroke)
        line(ecke_LU_k, ecke_LO_k, :stroke)
    finish()
end

fps = 30
eingabe_muster = joinpath(frame_dir, "frame_%04d.png")

# Variante A: mit FFMPEG_jll (funktioniert ohne manuelle System-Installation von ffmpeg)
FFMPEG_jll.ffmpeg() do exe
    run(`$exe -y -loglevel error -framerate $fps -i $eingabe_muster -c:v libx264 -pix_fmt yuv420p $out_mp4`)
end

println("Fertig! Siehe '", out_mp4, "'")
println("\nProgrammende\n")