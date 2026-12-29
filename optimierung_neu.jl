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

#Zustandsvektor aufstellen
x_sym  = [q; qP]       # 8 Zustände: [phi, z, b30, b20, phiP, zP, b30P, b20P]
xP_sym = [qP; qPP]     # 8 Ableitungen: [phiP, zP, b30P, b20P, phiPP, zPP, b30PP, b20PP]

#Konstanten einsetzen
K_num          = substitute.(K_matrix, (const_map,))
RS_flug_num    = substitute.(RS_zustand_flug, (const_map,))
RS_kontakt_num = substitute.(RS_zustand_kontakt, (const_map,))
g_flug_x_num        = substitute(g_flug[1], const_map)
g_flug_z_num        = substitute(g_flug[2], const_map)
g_kontakt_boden_num = substitute(g_kontakt[3], const_map)

# Residuum-Vektoren der Länge 8
res_flug_vec    = Symbolics.simplify.(K_num * xP_sym - RS_flug_num)
res_kontakt_vec = Symbolics.simplify.(K_num * xP_sym - RS_kontakt_num)

# Out of place Funktionen kompilieren
res_flug_oop, _    = Symbolics.build_function(res_flug_vec,    x_sym, xP_sym, [M; F_Bx; F_Bz],      expression = Val{false})
res_kontakt_oop, _ = Symbolics.build_function(res_kontakt_vec, x_sym, xP_sym, [M; F_Bx; F_Bz; F_N], expression = Val{false})
g_flug_x_func        = Symbolics.build_function(g_flug_x_num, q, expression = Val{false})
g_flug_z_func        = Symbolics.build_function(g_flug_z_num, q, expression = Val{false})
g_kontakt_boden_func = Symbolics.build_function(g_kontakt_boden_num, q, expression = Val{false})


# Wrapper für JuMP (gibt Vektor der Länge 8 zurück)
#notwendig, da JuMP nur Skalare entgegen nehmen kann, keine Vektoren wie in res_..._oop
dyn_flug(x1, x2, x3, x4, x5, x6, x7, x8,
         xp1, xp2, xp3, xp4, xp5, xp6, xp7, xp8,
         M_val, FBx_val, FBz_val) =
    res_flug_oop([x1, x2, x3, x4, x5, x6, x7, x8],
                 [xp1, xp2, xp3, xp4, xp5, xp6, xp7, xp8],
                 [M_val, FBx_val, FBz_val])

dyn_kontakt(x1, x2, x3, x4, x5, x6, x7, x8,
            xp1, xp2, xp3, xp4, xp5, xp6, xp7, xp8,
            M_val, FBx_val, FBz_val, FN_val) =
    res_kontakt_oop([x1, x2, x3, x4, x5, x6, x7, x8],
                    [xp1, xp2, xp3, xp4, xp5, xp6, xp7, xp8],
                    [M_val, FBx_val, FBz_val, FN_val])

#Ipopt-Modell bauen
model = Model(Ipopt.Optimizer)
set_attribute(model, "max_iter", 500)

laufzeit = 1.6 #s
N = 100  # Anzahl Zeitschritte
dt = laufzeit/N # Zeitschrittgröße

#Variablen einführen für Optimizer
JuMP.@variable(model, q[1:4, 1:N])
JuMP.@variable(model, qP[1:4, 1:N])
JuMP.@variable(model, qPP[1:4, 1:N])
JuMP.@variable(model, M[1:N])
JuMP.@variable(model, F_Bx[1:N])
JuMP.@variable(model, F_Bz[1:N])
JuMP.@variable(model, F_N[1:N])


#Bewegungsgleichungen dem Optimizer registrieren:
#JuMP-Operatoren sollen 8 Skalare zurückgeben anstatt einem Vektor mit 8 Einträgen

#Flugphase
for i in 1:8
    op_name = Symbol("dyn_flug_", i)
    f_i = (x1, x2, x3, x4, x5, x6, x7, x8,
           xp1, xp2, xp3, xp4, xp5, xp6, xp7, xp8,
           M_val, FBx_val, FBz_val) ->
        dyn_flug(x1, x2, x3, x4, x5, x6, x7, x8,
                 xp1, xp2, xp3, xp4, xp5, xp6, xp7, xp8,
                 M_val, FBx_val, FBz_val)[i]
    @eval JuMP.@operator($model, $(op_name), 19, $f_i)
end

#Kontaktphase
for i in 1:8
    op_name = Symbol("dyn_kontakt_", i)
    f_i = (x1, x2, x3, x4, x5, x6, x7, x8,
           xp1, xp2, xp3, xp4, xp5, xp6, xp7, xp8,
           M_val, FBx_val, FBz_val, FN_val) ->
        dyn_kontakt(x1, x2, x3, x4, x5, x6, x7, x8,
                    xp1, xp2, xp3, xp4, xp5, xp6, xp7, xp8,
                    M_val, FBx_val, FBz_val, FN_val)[i]
    @eval JuMP.@operator($model, $(op_name), 20, $f_i)
end

#Direkte Kollokation mit Trapezregel
for k in 1:(N-1), i in 1:4
    # Position <-> Geschwindigkeit
    JuMP.@constraint(model, q[i, k+1] - q[i, k] == 0.5 * dt * (qP[i, k] + qP[i, k+1]))
    # Geschwindigkeit <-> Beschleunigung
    JuMP.@constraint(model, qP[i, k+1] - qP[i, k] == 0.5 * dt * (qPP[i, k] + qPP[i, k+1]))
end

#Festen Abflugzeitpunkt festlegen
abflug_zeit = 1 #sekunden
k_abflug = round(Int,abflug_zeit / dt) #Iterationsschritt, bei dem der Abflug geschieht

#Bewegunsgleichungen als Nebenbedingungen einführen
#"zu wenig freiheitsgrade" vom Optimizer geht weg, wenn ich dyn_..._1 bis _4 lösche
for k in 2:(N-1)
    if k <= k_abflug
        #@constraint(model, dyn_kontakt_1(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k], F_N[k]) == 0)
        #@constraint(model, dyn_kontakt_2(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k], F_N[k]) == 0)
        #@constraint(model, dyn_kontakt_3(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k], F_N[k]) == 0)
        #@constraint(model, dyn_kontakt_4(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k], F_N[k]) == 0)
        @constraint(model, dyn_kontakt_5(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k], F_N[k]) == 0)
        @constraint(model, dyn_kontakt_6(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k], F_N[k]) == 0)
        @constraint(model, dyn_kontakt_7(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k], F_N[k]) == 0)
        @constraint(model, dyn_kontakt_8(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k], F_N[k]) == 0)
    else
        #@constraint(model, dyn_flug_1(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k]) == 0)
        #@constraint(model, dyn_flug_2(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k]) == 0)
        #@constraint(model, dyn_flug_3(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k]) == 0)
        #@constraint(model, dyn_flug_4(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k]) == 0)
        @constraint(model, dyn_flug_5(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k]) == 0)
        @constraint(model, dyn_flug_6(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k]) == 0)
        @constraint(model, dyn_flug_7(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k]) == 0)
        @constraint(model, dyn_flug_8(q[1,k], q[2,k], q[3,k], q[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qP[1,k], qP[2,k], qP[3,k], qP[4,k], qPP[1,k], qPP[2,k], qPP[3,k], qPP[4,k], M[k], F_Bx[k], F_Bz[k]) == 0)
    end
end

JuMP.@operator(model, g_flug_x_op, 4, (q1, q2, q3, q4) -> g_flug_x_func([q1, q2, q3, q4]))
JuMP.@operator(model, g_flug_z_op, 4, (q1, q2, q3, q4) -> g_flug_z_func([q1, q2, q3, q4]))
JuMP.@operator(model, g_kontakt_op, 4, (q1, q2, q3, q4) -> g_kontakt_boden_func([q1, q2, q3, q4]))

#geometrische Nebenbedingungen
for k in 1:N
    JuMP.@constraint(model, g_flug_x_op(q[1,k], q[2,k], q[3,k], q[4,k]) == 0)
    JuMP.@constraint(model, g_flug_z_op(q[1,k], q[2,k], q[3,k], q[4,k]) == 0)
end

for k in 1:k_abflug
    JuMP.@constraint(model, g_kontakt_op(q[1,k], q[2,k], q[3,k], q[4,k]) == 0)
end

#
for k in 2:(N-1)
    if k < k_abflug #Kontaktphase
        @constraint(model, F_N[k] >= 0)
    else #Flugphase
        @constraint(model, F_N[k] == 0)
    end
end

#= #z soll im Absprung nach oben gehen
min_flugzeit = 0.1 #s - so lang soll z mind. steigen
for k in k_abflug:k_abflug+Int(min_flugzeit/dt)
    @constraint(model, qP[2,k] >= 0)
end =#


#Drehmoment einschränken
M_max = 7.0
phiP_max = 10.0
for k in 1:N
    #TODO: welche Drehmomente erlauben?
    set_lower_bound(M[k], -M_max)
    set_upper_bound(M[k], M_max)

    #Winkelgeschwindigkeit auch einschränken
    for i in 1:N
        set_lower_bound(qP[1,i], -phiP_max)
        set_upper_bound(qP[1,i], phiP_max)
    end
end

#Drehmomentänderung begrenzen: im Datenblatt des Motors schauen
dM_max = 15.0 # Nm/s
for k in 1:(N-1)
    @constraint(model, -dM_max * dt <= M[k+1] - M[k] <= dM_max * dt)
end

#= #weitere Nebenbedingungen:
for k in 1:k_abflug
    @constraint(model, q[4,k] <= pi/2)
end =#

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
phi_start, b30_start, b20_start = sol.zero

q_verlauf_guess = zeros(4,N)

abflug_resthöhe = 0.03 #wie viel dem Roboter noch zur maximalen Ausstreckung der Beine beim Abflug fehlt
z_abflug = 2*l_val - abflug_resthöhe 

#zeitpunkt, wo der roboter am tiefsten ist
zeit_hocke = 0.8 #s
k_hocke = round(Int, zeit_hocke/dt)
z_hocke = 0.2 #m

for k in 1:k_hocke
    #lineare Interpolation
    #z_k = z_start + (k-1)*(z_hocke - z_start)/(k_hocke-1)

    #quadratische Interpolation
    z_k = z_hocke + (k - k_hocke)^2*(z_start - z_hocke)/(k_hocke)^2

    local sol = nlsolve((F, x) -> start_kinematik!(F, x, z_k), [-1.0, 1.0, 1.0])
    phi_k, b30_k, b20_k = sol.zero
    
    q_verlauf_guess[:, k] = [phi_k, z_k, b30_k, b20_k]
end

for k in k_hocke+1:k_abflug
    #linear interpolieren Anfang → Absprung
    # z_k = z_hocke + (k-k_hocke)*(z_abflug - z_hocke)/(k_abflug-k_hocke)

    #quadratisch interpolieren:
    z_k = z_hocke + (k-k_hocke)^2*(z_abflug-z_hocke)/(k_abflug-k_hocke)^2

    #rest der koordinaten lösen
    local sol = nlsolve((F, x) -> start_kinematik!(F, x, z_k), [-1.0, 1.0, 1.0])
    phi_k, b30_k, b20_k = sol.zero
    
    q_verlauf_guess[:, k] = [phi_k, z_k, b30_k, b20_k]
end

#Trajektorie für z hervorsagen (Modell: ganzes Bein ist starr)
#Startgeschwindigkeit, um nach diesem Modell Zielhöhe zu erreichen
ziel_hoehe = 0.5 #m
puffer_zielhoehe = 0.1 #m - könnte helfen, die Zielhöhe wirklich zu erreichen
v_0_start = sqrt(2*g_val*(ziel_hoehe + puffer_zielhoehe - z_abflug)) #2*l anstatt z_start

q_guess_abflug = q_verlauf_guess[:, k_abflug]

for k in k_abflug+1:N
    q_verlauf_guess[:, k] = q_guess_abflug
    q_verlauf_guess[2, k] = -1/2 * g_val * ((k-k_abflug) * dt)^2 + v_0_start * (k-k_abflug) * dt + z_abflug
end


#phi_start, b30_start, b20_start = sol.zero
#println("phi: ", phi_start, " z: ", z_start, " b30: ", b30_start, " b20: ", b20_start)


#= println("Bild der Ausgangslage wird erstellt...")
#Freezeframe vom Start

skala = 1000
skalieren(p::Point, s) = Point(p.x * s, p.y * s)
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

println("Fertig! Siehe 'Bilder/anfang_skelett.png'") =#

#Schätzwerte für Drehmoment anpassen
#FIXME: Geschätzter Momentenverlauf wahrscheinlich unrealistisch
M_verlauf_guess = zeros(N)
M_guess_absprung = -2.0 #Nm
M_guess_hocke = 1.0 #Nm
M_guess_anfang = 0.0 #Nm

for k in 1:k_hocke
    #global M_verlauf_guess[k] = M_guess_anfang + (k-1)*(M_guess_hocke - M_guess_anfang)/(k_hocke-1)
    #besser: zum geschätzten verlauf passen konstante drehmomente
    M_verlauf_guess[k] = M_guess_hocke
end
for k in k_hocke+1:k_abflug
    #global M_verlauf_guess[k] = M_guess_hocke + (k-k_hocke)*(M_guess_absprung - M_guess_hocke)/(k_abflug-k_hocke)
    #hier auch konstantes Moment
    M_verlauf_guess[k] = M_guess_absprung
end

skala = 1000
skalieren(p::Point, s) = Point(p.x * s, p.y * s)

println("Video der geratenen Trajektorie wird erstellt...")
#Videoausgabe
#TODO: Videoausgabe als Funktion
n_frames = size(N, 2)
frame_dir_guess = joinpath(@__DIR__, "Bilder", "frames_guess")
out_mp4_guess   = joinpath(@__DIR__, "Bilder", "trajektorie_guess.mp4")
mkpath(frame_dir_guess)

for k in 1:N
    phi_k = q_verlauf_guess[1, k]
    z_k = q_verlauf_guess[2, k]
    b30_k = q_verlauf_guess[3, k]
    b20_k = q_verlauf_guess[4, k]

    local M_verhaeltnis = M_verlauf_guess[k]/M_guess_max

    frame_pfad = joinpath(frame_dir_guess, "frame_$(lpad(k, 4, '0')).png")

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


        local radius_M = 6 #üx

        local M_ursprung = 20 # px
        local M_max_hoehe = 400
        local M_graph_x = -200

        sethue("gray")
        setline(1)
        local laenge_M_linie = 5 # px
        line(Point(M_graph_x - laenge_M_linie, M_ursprung), Point(M_graph_x + laenge_M_linie, M_ursprung), :stroke)
        line(Point(M_graph_x - laenge_M_linie, M_ursprung + M_max_hoehe), Point(M_graph_x + laenge_M_linie, M_ursprung + M_max_hoehe), :stroke)
        line(Point(M_graph_x, M_ursprung), Point(M_graph_x, M_ursprung + M_max_hoehe), :stroke)

        #Drehmoment-Anzeige
        if M_verhaeltnis >= -0.05 #etwas puffer damit es nicht blinkt
            sethue("red")
        else
            sethue("blue")
            M_verhaeltnis *= -1
        end

        punkt_drehmoment = Point(M_graph_x, M_ursprung + M_verhaeltnis * (M_max_hoehe - M_ursprung))
        circle(punkt_drehmoment, radius_M, :fill)

    finish()
end

fps = round(Int,1/dt)
eingabe_muster_guess = joinpath(frame_dir_guess, "frame_%04d.png")

FFMPEG_jll.ffmpeg() do exe
    run(`$exe -y -loglevel error -framerate $fps -i $eingabe_muster_guess -c:v libx264 -pix_fmt yuv420p $out_mp4_guess`)
end
println("Fertig! Siehe '", out_mp4_guess, "'")

t_plot = (0:N-1) .* dt

trajektorie_guess_plt = plot(
    t_plot, q_verlauf_guess[2, :];
    xlabel = "Zeit t [s]",
    ylabel = "Höhe z [m]",
    title = "Geschätzte Trajektorie bis Zielhöhe $(ziel_hoehe) m",
    label = "z_trajektorie_start",
    lw = 2
)

drehmoment_guess_plt = plot(
    t_plot, M_verlauf_guess;
    xlabel = "Zeit t [s]",
    ylabel = "Drehmoment M [Nm]",
    title = "Optimaler Momentenverlauf, Schätzung",
    label = "z_trajektorie_start",
    lw = 2
)

plt_guess = plot(trajektorie_guess_plt, drehmoment_guess_plt, layout=(2, 1), size=(800, 600))
display(plt_guess)

#übergeben von schätzungswerten für den solver: Startwerte für jeden Zeitschritt + konst. Drehmoment
for k in 1:N
    set_start_value(q[1, k], q_verlauf_guess[1, k]) 
    set_start_value(q[2, k], q_verlauf_guess[2, k])
    set_start_value(q[3, k], q_verlauf_guess[3, k])
    set_start_value(q[4, k], q_verlauf_guess[4, k])
    set_start_value(M[k], M_verlauf_guess[k])
end

# aus diesen Werten Schätzungswerte für qP und qPP
qP_guess  = zeros(4, N)
qPP_guess = zeros(4, N)

# geschätzte Geschwindigkeiten aus q_verlauf_guess
for k in 1:N, i in 1:4
    if k == 1
        qP_guess[i, k] = (q_verlauf_guess[i, 2] - q_verlauf_guess[i, 1]) / dt
    elseif k == N
        qP_guess[i, k] = (q_verlauf_guess[i, N] - q_verlauf_guess[i, N-1]) / dt
    else
        qP_guess[i, k] = (q_verlauf_guess[i, k+1] - q_verlauf_guess[i, k-1]) / (2 * dt)
    end
end

# geschätzte Beschleunigungen aus qP_guess
for k in 1:N, i in 1:4
    if k == 1
        qPP_guess[i, k] = (qP_guess[i, 2] - qP_guess[i, 1]) / dt
    elseif k == N
        qPP_guess[i, k] = (qP_guess[i, N] - qP_guess[i, N-1]) / dt
    else
        qPP_guess[i, k] = (qP_guess[i, k+1] - qP_guess[i, k-1]) / (2 * dt)
    end
end

# Startwerte für qP und qPP an JuMP übergeben
for k in 1:N, i in 1:4
    set_start_value(q[i, k],   q_verlauf_guess[i, k])
    set_start_value(qP[i, k],  qP_guess[i, k])
    set_start_value(qPP[i, k], qPP_guess[i, k])
end

#Startwerte für Koord. und Geschw. übergeben
@constraint(model, q[:, 1] == [phi_start, z_start, b30_start, b20_start])
@constraint(model, qP[:, 1] == zeros(4))


println("Optimizer startet...")
#Endwert: Sprunghöhe (muss noch wirklich ausgewählt werden)
JuMP.@variable(model, z_max)

#= #setzt z_max höher als die eigentliche max. Höhe
for k in k_abflug:N
    @constraint(model, z_max >= q[2, k])
end
@constraint(model, z_max >= ziel_hoehe) =#

#Zeitpunkt der maximalen Flughöhe abschätzen (zP = 0):
t_max = sqrt(2*(ziel_hoehe - 2*l_val)/g_val) #2*l_val als Höhe bei voll ausgestrecktem Bein (beim Absprung)
k_hochpunkt = k_abflug + round(Int,t_max/dt)

@constraint(model, q[2, k_hochpunkt] >= ziel_hoehe)

# erleichtert den Rechenaufwand des Optimizers: Drehmoment null nach Abflug
@constraint(model, M[k_abflug+1:N] == 0)
#Zielfunktion J: Energieminimierung
@objective(model, Min, sum(0.5 * (M[k]^2 + M[k+1]^2) * dt for k in 1:(N-1)))

optimize!(model)

status_optimizer = termination_status(model)
if status_optimizer == MOI.LOCALLY_SOLVED
    println("Optimierung erfolgreich!")
elseif status_optimizer == MOI.ALMOST_LOCALLY_SOLVED
    println("Optimierung erfolgreich mit leicht gelockerten Toleranzen. Ergebnisse prüfen.")
else
    println("Optimierung blieb ohne Erfolg. Ergebnisse nicht brauchbar.")
end
if status_optimizer != MOI.LOCALLY_SOLVED
    report = primal_feasibility_report(model)
    for (con, viol) in sort(collect(report), by = x -> -x[2])[1:min(8, length(report))]
        println("Verletzung = ", viol, "  |  ", con)
    end
end

optimal_M = value.(M)
optimal_trajectory = value.(q)

println("Verläufe geplottet...")

#Plotten: koordinaten
t = 0:dt:(N-1)*dt
p1 = plot(t, optimal_trajectory[1, :], label="q₁ (phi)", lw=2)
plot!(p1, t, optimal_trajectory[2, :], label="q₂ (z)", lw=2)
plot!(p1, t, optimal_trajectory[3, :], label="q₃ (b30)", lw=2)
plot!(p1, t, optimal_trajectory[4, :], label="q₄ (b20)", lw=2)
vline!(p1, [abflug_zeit], label="Abflug", ls=:dash, color=:black)
ylabel!(p1, "Koordinaten [rad / m]")
title!(p1, "Optimale Trajektorie")

#Plotten: Drehmomentverlauf M
p2 = plot(t, optimal_M, label="M (optimiert)", lw=2, color=:crimson)
plot!(p2, t, M_verlauf_guess, label="M (Schätzung)", lw=2, ls=:dash, color=:gray)
vline!(p2, [abflug_zeit], label="Abflug", ls=:dash, color=:black)
xlabel!(p2, "Zeit t [s]")
ylabel!(p2, "Drehmoment M [Nm]")
title!(p2, "Momentenverlauf")

# Beide Plots anzeigen
plt = plot(p1, p2, layout=(2, 1), size=(800, 600))
display(plt)

println("Maximal erreichte Höhe: ", maximum(optimal_trajectory[2, :]), " m.")

println("Video wird erstellt...")
#Videoausgabe
#TODO: Video beschriften (für Präsentation)
n_frames = size(optimal_trajectory, 2)
frame_dir = joinpath(@__DIR__, "Bilder", "frames")
out_mp4   = joinpath(@__DIR__, "Bilder", "trajektorie.mp4")
mkpath(frame_dir)

for k in 1:N
    phi_k, z_k, b30_k, b20_k = optimal_trajectory[:, k] # ggf. anpassen
    frame_pfad = joinpath(frame_dir, "frame_$(lpad(k, 4, '0')).png")
    local M_verhaeltnis = optimal_M[k]/M_max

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

        local radius_M = 6 #üx

        local M_ursprung = 20 # px
        local M_max_hoehe = 400
        local M_graph_x = -200

        sethue("gray")
        setline(1)
        local laenge_M_linie = 5 # px
        line(Point(M_graph_x - laenge_M_linie, M_ursprung), Point(M_graph_x + laenge_M_linie, M_ursprung), :stroke)
        line(Point(M_graph_x - laenge_M_linie, M_ursprung + M_max_hoehe), Point(M_graph_x + laenge_M_linie, M_ursprung + M_max_hoehe), :stroke)
        line(Point(M_graph_x, M_ursprung), Point(M_graph_x, M_ursprung + M_max_hoehe), :stroke)

        #Drehmoment-Anzeige
        if M_verhaeltnis >= 0
            sethue("red")
        else
            sethue("blue")
            M_verhaeltnis *= -1
        end

        punkt_drehmoment = Point(M_graph_x, M_ursprung + M_verhaeltnis * (M_max_hoehe - M_ursprung))
        circle(punkt_drehmoment, radius_M, :fill)
        
    finish()
end

fps = round(Int,1/dt)
eingabe_muster = joinpath(frame_dir, "frame_%04d.png")

FFMPEG_jll.ffmpeg() do exe
    run(`$exe -y -loglevel error -framerate $fps -i $eingabe_muster -c:v libx264 -pix_fmt yuv420p $out_mp4`)
end

println("Fertig! Siehe '", out_mp4, "'")
println("\nProgrammende\n")