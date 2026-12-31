using Symbolics
using LinearAlgebra

println("Herleitung der Bewegungsgleichungen läuft...")

#Variablen definieren
Symbolics.@variables phi, z, b30, b20
Symbolics.@variables phiP, zP, b30P, b20P
Symbolics.@variables phiPP, zPP, b30PP, b20PP
Symbolics.@variables M, F2_Bx, F2_Bz, F3_Bx, F3_Bz
Symbolics.@variables L, l, l_S1, l_S3, l_C, d, d_x, d_z, a_z, a_x, b, b_x, b_z, l_F, gam_F, gam_D, gam_B, l_S4x, l_S4z, l_S2, gam_S2, m_1, m_2, m_3, m_4, J_1, J_2, J_3, l_0, k, g

#generalisierte Koordinaten ordnen
q = [phi, z, b30, b20]
#q_formel = ["\\varphi", "z", "\\beta_{30}", "\\beta_{20}"]
qP = [phiP, zP, b30P, b20P]
qPP = [phiPP, zPP, b30PP, b20PP]

#Schwerpunktlagen
r_S1 = [
    -l_S1 * sin(phi)
    0
    z - l_S1 * cos(phi)
]

#vorzeichen von gamma_S2 ist minus
r_S2 = [
    -l * sin(phi) - l_S2 * sin(b20 - gam_S2)
    0
    z - l * cos(phi) - l_S2 * cos(b20 - gam_S2)
]

r_S3 = [
    -a_x - l_S3 * sin(b30)
    0
    z - a_z - l_S3 * cos(b30)
]

r_S4 = [
    -l_S4x
    0
    z - l_S4z
]

#Gelenklagen
r_C = [
    -l_C * sin(phi)
    0
    z - l_C * cos(phi)
]

r_D = [
    -l * sin(phi) + d * sin(b20 + gam_D)
    0
    z - l * cos(phi) + d * cos(b20 + gam_D)
]

r_B2 = [
    -l * sin(phi) - b * sin(b20 + gam_B)
    0
    z - l * cos(phi) - b * cos(b20 + gam_B)
]

r_B3 = [
    -a_x - L * sin(b30)
    0
    z - a_z - L * cos(b30)
]

r_F = [
    -l * sin(phi) - l_F * sin(b20 + gam_F)
    0
    z - l * cos(phi) - l_F * cos(b20 + gam_F)
]

#Schwerpunktgeschwindigkeiten der Körper
v_S1 = Symbolics.simplify.(Symbolics.jacobian(r_S1, q) * qP)
v_S2 = Symbolics.simplify.(Symbolics.jacobian(r_S2, q) * qP)
v_S3 = Symbolics.simplify.(Symbolics.jacobian(r_S3, q) * qP)
v_S4 = Symbolics.simplify.(Symbolics.jacobian(r_S4, q) * qP)

#kinetische Energie
#Rotationsterme (Summe in einer Formel)
T_energie = 1/2 * (J_1 * qP[1]^2 + J_2 * qP[4]^2 + J_3 * qP[3]^2)
#Translationsterme (Summe in 4 Formeln)
T_energie += 1/2 * m_1 * dot(v_S1, v_S1)
T_energie += 1/2 * m_2 * dot(v_S2, v_S2)
T_energie += 1/2 * m_3 * dot(v_S3, v_S3)
T_energie += 1/2 * m_4 * dot(v_S4, v_S4)
#Vereinfachen
T_energie = Symbolics.simplify(T_energie)

#potentielle Energie (Feder)
r_CD = r_C - r_D
s_F_auslenkung = sqrt(dot(r_CD, r_CD)) - l_0
V_F = Symbolics.simplify(1/2 * k * s_F_auslenkung^2)

#potentielle Energie (Schwerkraft)
V_1 = m_1 * g * r_S1[3]
V_2 = m_2 * g * r_S2[3]
V_3 = m_3 * g * r_S3[3]
V_4 = m_4 * g * r_S4[3]

V_energie = V_F + V_1 + V_2 + V_3 + V_4

#generalisierte Kraft des Antriebsmoments
Symbolics.@variables M
Q_M = [
    M
    0
    0
    0
]

#Gelenkkräfte einführen
Symbolics.@variables F_B2x F_B2z F_B3x F_B3z

F_B2 = [
    F_B2x
    0
    F_B2z
]

F_B3 = [
    F_B3x
    0
    F_B3z
]

# Jacobi-Matrizen der Ortsvektoren bezüglich q
J_B2 = Symbolics.jacobian(r_B2, q)
J_B3 = Symbolics.jacobian(r_B3, q)

Q_B = Symbolics.simplify.(
    transpose(J_B2) * F_B2 +
    transpose(J_B3) * F_B3
)

#Lagrange-Funktion
L_func = T_energie - V_energie

#Gelenk schließen: geometrische Bedingungen für Flugphase
g_Bx = Symbolics.simplify(r_B3[1] - r_B2[1])
g_Bz = Symbolics.simplify(r_B3[3] - r_B2[3])

g_flug = [
    g_Bx
    g_Bz
]

g_N = Symbolics.simplify(r_F[3])

g_kontakt = [
    g_Bx
    g_Bz
    g_N
]


#Zusammenhänge zwischen F_B2 und F_B3
Symbolics.@variables F_Bx F_Bz

subs_B = Dict(
    F_B2x => -F_Bx,
    F_B2z => -F_Bz,
    F_B3x =>  F_Bx,
    F_B3z =>  F_Bz
)

Q_ZB = Symbolics.simplify.(
    Symbolics.substitute.(Q_B, Ref(subs_B))
)

#Normalkraft im Bodenkontakt einführen
Symbolics.@variables F_N
F_fuss = [
    0
    0
    F_N
]

# Jacobi-Matrix des Ortsvektors bezüglich q
J_F = Symbolics.jacobian(r_F, q)

# Generalisierte Zwangskräfte aus virtueller Arbeit
Q_ZF = Symbolics.simplify.(
    transpose(J_F) * F_fuss
)

# Partielle Ableitungen der Lagrange-Funktion
dL_dq = Symbolics.gradient(L_func, q)
dL_dqP = Symbolics.gradient(L_func, qP)

#d/dt * dL/dqP wird nach Kettenregel abgeleitet
#ergibt einen Teil partial(dL/dqP)/partialqP * qPP → die Massenmatrix! (ohne das *qPP)
M_q = Symbolics.simplify.(
    Symbolics.jacobian(dL_dqP, qP)
)

#und einen Teil partial(dL/dqP)/partialq * qP → das was auf der rechten Seite davon übrig bleibt!
d_dt_dL_dqP_rechts = Symbolics.simplify.(
    Symbolics.jacobian(dL_dqP, q) * qP
)

#Vektorfunktion f
f_vektor = Symbolics.simplify(Q_M - d_dt_dL_dqP_rechts + dL_dq)



#Rechte Seite der Zustandsgleichung für Flug-/Kontaktphase
flug_vektor = Symbolics.simplify(f_vektor + Q_ZB)
kontakt_vektor = Symbolics.simplify(f_vektor + Q_ZB + Q_ZF)#TODO: wofür brauche ich denn die Koeffizientenmatrix?

#Koeffizientenmatrix aufstellen
n_q = length(q)
K_matrix = zeros(Num, 2*n_q, 2*n_q)
# Kinematische Zustandsgleichungen
K_matrix[1:n_q, 1:n_q] = Matrix{Int}(I, n_q, n_q)
# Dynamische Zustandsgleichungen
K_matrix[n_q+1:2*n_q, n_q+1:2*n_q] = M_q

#Rechte Seite der Zustandsformulierung
RS_zustand_flug = [
    qP
    flug_vektor
]
RS_zustand_kontakt = [
    qP
    kontakt_vektor
]

#für Schätzen der Normalkraft:
#Schwerpunkt des gesamten Beins
z_S = 1/(m_1+m_2+m_3+m_4)*(m_1*r_S1[3]+m_2*r_S2[3]+m_3*r_S3[3]+m_4*r_S4[3])
z_SP = dot(Symbolics.gradient(z_S,q),qP)
z_SPP = dot(Symbolics.gradient(z_SP,q),qP) + dot(Symbolics.gradient(z_SP,qP),qPP)

#Normalkraft
F_N_formel = Symbolics.simplify((m_1+m_2+m_3+m_4)*(z_SPP + g))