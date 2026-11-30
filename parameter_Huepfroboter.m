close all
clear all
clc

% Geometrie [m]
l   = 200e-3; %
L   = 182e-3;
a_x = 39.75e-3;
a_z = 57.62e-3;
b_x = 8.62e-3;
b_z = 33.92e-3;
d_x = 18.02e-3;
d_z = 36.39e-3;
l_C = 110.00e-3; %erste Variante
% l_C = 135.71e-3; %zweite Variante
% l_C = 170.00e-3; %dritte Variante

% Schwerpunktlagen in körperfesten Koordinatensystemen [m]
r_S1x = 0;
r_S1z = -92.62e-3;
r_S2x = +13.78e-3;
r_S2z = -42.2e-3;
r_S3x = 0;
r_S3z = -91e-3;
r_S4x = -50e-3; % Für aktuelles Modell nicht erforderlich
r_S4z = -40e-3; % Für aktuelles Modell nicht erforderlich
% 

% Massen [kg]
rho=2660; %Dichte in kg/m³ Aluminium
m1 = 0.04969528;
m2 = 0.13610617;
m3 = 0.04495043;
m4 = 0.15093197;

% Massenträgheitsmomente bezüglich der Schwerpunktachsen [kg*m^2]
Jyy1 = 0.00020301;
Jyy2 = 0.00040921;
Jyy3 = 0.00013499;
Jyy4 = 0.00027681; % Für aktuelles Modell nicht erforderlich

% Federparameter
k   = 100;   % Federsteifigkeit [N/m]
%Die Feder ist als Gummiband (nur Zugfeder) im Punkt C (Körper 1) befestigt, 
%wird in D umgelenkt und auf der Strecke DF im Abstand l_D von D (Körper 2) befestigt
%Federpotential = 0.5*k*( betrag(l_CD) + l_D - Urlänge_Band)^2
%für stets gespannte Feder ist hinreichend "l_D > Urlänge_Band"
% -> Parameter "l_0 < 0" für Federpotential = 0.5*k*( betrag(l_CD) - l_0)^2
l_0 = -0.05; % Effektive ungespannte Federlänge [m]
             
% Erdbeschleunigung [m/s^2]
g = 9.81;