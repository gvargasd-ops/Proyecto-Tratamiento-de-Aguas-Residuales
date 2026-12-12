%% SCRIPT 2: SÍNTESIS DEL CONTROLADOR ROBUSTO H-INFINITO (SECCIÓN III)
clear; clc; close all;

s = tf('s');

% 1. Planta nominal + Filtro del analizador (tau_m = 0.2 h) + Retardo PLC (Ts/2 = 0.05 h)
G_cstr    = 2977.2 / (s + 3.948);
G_sensor  = 1 / (0.2*s + 1);
G_retardo = pade(exp(-0.05*s), 1);

G_nom = G_cstr * G_sensor * G_retardo;

% 2. Funciones de ponderación (Sensibilidad mixta S / KS / T)
W1 = 0.5 * (s + 1.5) / (s + 2e-4);
W2 = tf(15);
W3 = 1.4 * (0.25*s + 0.45) / (0.05*s + 1);

% 3. Síntesis H-infinito mediante mixsyn
[K_full, ~, gamma] = mixsyn(G_nom, W1, W2, W3);

fprintf('=== RESULTADOS SÍNTESIS H-INFINITO ===\n');
fprintf('Índice óptimo gamma = %.4f (Debe ser < 1)\n', gamma);

% 4. Reducción a primer orden para implementación industrial
K_red = reduce(K_full, 1);
fprintf('\nControlador H-infinito reducido a orden 1 K(s):\n');
tf(K_red)

% Márgenes de estabilidad en lazo abierto L(s) = G_nom(s)*K_red(s)
L = G_nom * K_red;
[Gm, Pm, ~, ~] = margin(L);
fprintf('Margen de Ganancia = %.2f dB | Margen de Fase = %.2f grados\n\n', 20*log10(Gm), Pm);

% 5. Discretización por Tustin (Ts = 0.1 h) para Simulink y PLC M340
Ts = 0.1;
K_disc = c2d(K_red, Ts, 'tustin');
fprintf('Controlador Discreto K(z) para PLC Modicon M340 (Ts = 0.1 h):\n');
tf(K_disc)

% 6. FIGURA 3: Verificación frecuencial (Valores singulares vs 1/W)
S_sens  = feedback(1, G_nom * K_red);
KS_sens = feedback(K_red, G_nom);
T_sens  = feedback(G_nom * K_red, 1);

w = logspace(-4, 2, 500);
figure('Color', 'w', 'Position', [100, 100, 800, 480]);

subplot(3,1,1);
bodemag(S_sens, 'b', 1/W1, 'r--', w); grid on;
title(['Verificación Frecuencial H_\infty (\gamma = ', num2str(gamma, '%.2f'), ')']);
legend('|S(j\omega)|', '1/|W_1(j\omega)|', 'Location', 'southeast');

subplot(3,1,2);
bodemag(KS_sens, 'b', 1/W2, 'r--', w); grid on;
legend('|K(j\omega)S(j\omega)|', '1/|W_2(j\omega)|', 'Location', 'southwest');

subplot(3,1,3);
bodemag(T_sens, 'b', 1/W3, 'r--', w); grid on;
legend('|T(j\omega)|', '1/|W_3(j\omega)|', 'Location', 'southwest');