%% SCRIPT 3: INICIALIZACIÓN Y MÉTRICAS DE SIMULINK (SECCIÓN IV)
% Paso A: Ejecutar ANTES de correr el diagrama de Simulink (Tiempo = 240 h)
Ts    = 0.1;            % Tiempo de muestreo PLC (h)
D_nom = 0.03714;        % Punto de operación nominal D* (h^-1)
D_max = 0.0857;         % Límite superior bombas 30 m3/h
S_eq  = 22.8;           % DQO equilibrio nominal (mg/L)
X_eq  = 1488.6;         % Biomasa equilibrio nominal (mg/L)

% Extrae coeficientes de K(z) generado en el Script 2
[num_z, den_z] = tfdata(K_disc, 'v');
fprintf('Variables listas. Ejecuta ahora el modelo en Simulink.\n');

%% Paso B: Ejecutar DESPUÉS de correr Simulink (requiere bloques To Workspace: S_out y D_out)
if exist('S_out', 'var') && exist('D_out', 'var')
    idx    = tout >= 12; % Evaluar después del arranque (t > 12 h)
    t_eval = tout(idx);
    S_eval = S_out(idx);
    D_eval = D_out(idx);

    Sr_eval = 25 * ones(size(t_eval));
    Sr_eval(t_eval >= 72) = 40;

    IAE     = trapz(t_eval, abs(S_eval - Sr_eval));
    DQO_max = max(S_eval);
    TV_D    = sum(abs(diff(D_eval)));

    fprintf('\n=== INDICADORES DE DESEMPEÑO EN SIMULINK (t > 12 h) ===\n');
    fprintf('IAE acumulado:         %.1f mg*h/L\n', IAE);
    fprintf('DQO máxima alcanzada:  %.2f mg/L\n', DQO_max);
    fprintf('Variación total de D:  %.2f h^-1\n', TV_D);
end