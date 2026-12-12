%% SCRIPT 1: MODELADO CSTR, PLANO DE FASE Y LINEALIZACIÓN (SECCIÓN II)
clear; clc; close all;

% 1. Parámetros nominales de la planta (Tabla I)
Q_nom = 312 / 24;       % Caudal medio: 13 m3/h (312 m3/día)
V     = 350;            % Volumen cámara biológica (m3)
D_nom = Q_nom / V;      % Dilución nominal: 0.03714 h^-1
D_max = 30 / V;         % Dilución máxima bombas 30 m3/h: 0.0857 h^-1
Sin   = 3000;           % DQO de entrada nominal (mg/L)
mumax = 0.20;           % Tasa máxima de crecimiento (h^-1)
Ks    = 100;            % Constante de semisaturación (mg/L)
Y     = 0.5;            % Rendimiento celular (mg X / mg S)

% 2. Puntos de equilibrio y bifurcación
S_eq = (Ks * D_nom) / (mumax - D_nom);
X_eq = Y * (Sin - S_eq);
D_crit = (mumax * Sin) / (Ks + Sin);

fprintf('=== EQUILIBRIOS Y BIFURCACIÓN ===\n');
fprintf('E1 (Operación): X* = %.1f mg/L, S* = %.2f mg/L\n', X_eq, S_eq);
fprintf('E0 (Lavado):    X0 = 0.0 mg/L,    S0 = %.1f mg/L\n', Sin);
fprintf('D_crit = %.4f h^-1\n\n', D_crit);

% 3. Linealización local en E1 y función de transferencia
dmu_dS = (mumax * Ks) / (Ks + S_eq)^2;
A = [0,              dmu_dS * X_eq;
    -D_nom / Y,     -D_nom - (dmu_dS * X_eq)/Y];
B = [-X_eq; Sin - S_eq];
C = [0, 1];
D_ss = 0;

sys_ss = ss(A, B, C, D_ss);
G_red = minreal(tf(sys_ss)); % Cancelación del modo no controlable

fprintf('=== MODELO LINEALIZADO ===\n');
fprintf('Autovalores de A: %.4f h^-1 y %.4f h^-1\n', eig(A));
G_red

% 4. FIGURA 1: Plano de fase X-S (D nominal vs. D > D_crit) SIN HOLD
figure('Color', 'w', 'Position', [80, 100, 950, 420]);
cond_ini = [200 2500; 1800 2500; 1800 500; 300 500; 900 1800; 1200 100];
t_fase = linspace(0, 600, 1000); % Malla de tiempo fija para agrupar en matriz

S_inv = linspace(0, Sin, 1000)';
X_inv = Y * (Sin - S_inv); % Recta invariante z = 0

% Subfigura (a): D = D_nom (Convergencia a E1)
S_mat_a = zeros(length(t_fase), size(cond_ini, 1));
X_mat_a = zeros(length(t_fase), size(cond_ini, 1));
ode_a = @(t, x) [((mumax*x(2)/(Ks+x(2))) - D_nom)*x(1);
    D_nom*(Sin - x(2)) - ((mumax*x(2)/(Ks+x(2)))*x(1))/Y];

for i = 1:size(cond_ini, 1)
    [~, traj] = ode45(ode_a, t_fase, cond_ini(i, :)');
    S_mat_a(:, i) = traj(:, 2);
    X_mat_a(:, i) = traj(:, 1);
end

subplot(1, 2, 1);
plot(S_inv, X_inv, 'k--', S_mat_a, X_mat_a, 'b-', S_eq, X_eq, 'go', Sin, 0, 'ro', 'LineWidth', 1.2);
grid on;
xlabel('Sustrato DQO, S (mg/L)'); ylabel('Biomasa, X (mg/L)');
title('(a) D = 0.0371 h^{-1} < D_{crit} (Converge a E_1)');
legend('Invariante z=0', 'Trayectorias', 'Location', 'northeast');

% Subfigura (b): D = 0.21 h^-1 > D_crit (Lavado hacia E0)
D_wash = 0.21;
S_mat_b = zeros(length(t_fase), size(cond_ini, 1));
X_mat_b = zeros(length(t_fase), size(cond_ini, 1));
ode_b = @(t, x) [((mumax*x(2)/(Ks+x(2))) - D_wash)*x(1);
    D_wash*(Sin - x(2)) - ((mumax*x(2)/(Ks+x(2)))*x(1))/Y];

for i = 1:size(cond_ini, 1)
    [~, traj] = ode45(ode_b, t_fase, cond_ini(i, :)');
    S_mat_b(:, i) = traj(:, 2);
    X_mat_b(:, i) = traj(:, 1);
end

subplot(1, 2, 2);
plot(S_inv, X_inv, 'k--', S_mat_b, X_mat_b, 'r-', Sin, 0, 'ro', 'LineWidth', 1.2);
grid on;
xlabel('Sustrato DQO, S (mg/L)'); ylabel('Biomasa, X (mg/L)');
title('(b) D = 0.21 h^{-1} > D_{crit} (Lavado E_0)');

% 5. FIGURA 2: Validación Lineal vs No Lineal (Escalón +100% en D) SIN HOLD
t_step = (0:0.05:15)';
delta_D = D_nom;
[y_lin, ~] = step(G_red * delta_D, t_step);
S_lin = S_eq + y_lin;

ode_nl = @(t, x) [((mumax*x(2)/(Ks+x(2))) - (D_nom+delta_D))*x(1);
    (D_nom+delta_D)*(Sin - x(2)) - ((mumax*x(2)/(Ks+x(2)))*x(1))/Y];
[~, x_nl] = ode45(ode_nl, t_step, [X_eq; S_eq]);

figure('Color', 'w', 'Position', [100, 150, 720, 400]);
plot(t_step, x_nl(:,2), 'b-', t_step, S_lin, 'r--', 'LineWidth', 2);
grid on;
xlabel('Tiempo (h)'); ylabel('DQO de salida S(t) [mg/L]');
title('Validación en MATLAB: Modelo No Lineal vs. G(s) (Escalón +100% en D)');
legend('Planta No Lineal CSTR (ode45)', 'Modelo Linealizado G(s)', 'Location', 'southeast');