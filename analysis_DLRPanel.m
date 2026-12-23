% Flutter of a heated steel panel at Mach 5.33, compared with a wind tunnel test
% at DLR: run 25 in Daub, Willems & Guelhan, J. Sound Vib. 531 (2022), 116714
clc;
clear;
close all;

create_ClampedPlateModel

%% Flow
Minf  = 5.33;
gamma = 1.4;
Rgas  = 287;                                   % [J/(kg*K)]
T0    = 390;                                   % total temperature [K]
p0    = 0.983 * 1250e3;                        % total pressure [Pa]

ratio = 1 + (gamma-1)/2 * Minf^2;
Tinf  = T0 / ratio;
pinf  = p0 / ratio^3.5;
Uinf  = Minf * sqrt(gamma * Rgas * Tinf);

% first-order piston theory
coeff = gamma * pinf * Minf^2 / sqrt(Minf^2-1);
struct_mat_Aw    = coeff * struct_mat_Aw_not_scaled;
struct_mat_Awdot = coeff / Uinf * struct_mat_Awdot_not_scaled;

%% Heating and pressure during the run
t_end = 25;                                    % [s]
t_in  = (0 : 1e-3 : t_end).';

% the panel is thin, so it warms up as one lump
cp_air  = 1005;                                % [J/(kg*K)]
c_steel = 500;
stanton = 6.5e-4;                              % measured
T_start = 295;                                 % [K]
T_recovery = Tinf * (1 + 0.89 * (gamma-1)/2 * Minf^2);
time_const = rho_m * c_steel * h / (stanton * pinf / (Rgas*Tinf) * Uinf * cp_air);
dT = (T_recovery - T_start) * (1 - exp(-t_in / time_const));

% cavity pressure behind the panel, read off figure 22f, [s] and [Pa]
p_cavity = [0 1530; 1 1555; 2 1600; 3 1640; 4 1680; 5 1720; 7.5 1800; 10 1890; ...
    12.5 1970; 15 2020; 17.5 2100; 20 2150; 22.5 2220; 25 2290];
p_flow = 1555;                                 % on the flow side [Pa]
dp = interp1(p_cavity(:,1), p_cavity(:,2), t_in) - p_flow;

%% Time marching
dt = 5e-5;
Nt = round(t_end / dt);
steps_input = 20;                              % heating and pressure, every 1 ms
steps_noise = 4;                               % noise and saved points, every 0.2 ms

% random pressure of 40 Pa rms, assumed. Flutter needs something to grow from
rng(1);
noise = 40 * randn(Nt/steps_noise, 1);

q_out = zeros(Nt/steps_noise, NModes_w);
y     = zeros(2*NModes_w, 1);                  % flat and at rest
for it = 1:Nt
    if mod(it-1, steps_input) == 0
        j = (it-1)/steps_input + 1;
        struct_mat_K_hot = struct_mat_K + struct_mat_Kth * dT(j);
    end
    if mod(it-1, steps_noise) == 0
        F_load = struct_mat_Q * (dp(j) + noise((it-1)/steps_noise + 1));
    end

    % Runge-Kutta with a fixed step, because the noise is not smooth
    rhs = @(y) rhs_func_aero(y, NModes_w, struct_mat_Minv, struct_mat_K_hot, struct_mat_L2, ...
        struct_mat_Aw, struct_mat_C + struct_mat_Awdot, F_load);
    k1 = rhs(y);
    k2 = rhs(y + dt/2 * k1);
    k3 = rhs(y + dt/2 * k2);
    k4 = rhs(y + dt   * k3);
    y  = y + dt/6 * (k1 + 2*k2 + 2*k3 + k4);

    if mod(it, steps_noise) == 0
        q_out(it/steps_noise,:) = y(1:NModes_w).';
    end
    if mod(it, Nt/10) == 0
        fprintf('Time marching: %.0f%%\n', 100*it/Nt);
    end
end
t_out = (1:Nt/steps_noise).' * steps_noise * dt;

%% Export the actual MATLAB simulation for the animation
export_animation_results

%% Compare with the test
% deflection at the middle sensor, 155 mm from the leading edge
w = q_out * psi_w_at(0.155, 0) / h;

% the measured curve gives the lowest and highest deflection in each 0.12 s
measured = csvread('dlr_panel_deflection.csv', 1, 0);
t_m      = measured(:,1);
measured = measured(:,2:3) * 1e-3 / h;
model    = nan(size(measured));
for n = 1:numel(t_m)
    in_slice = abs(t_out - t_m(n)) <= 0.06;
    if any(in_slice)
        model(n,:) = [min(w(in_slice)), max(w(in_slice))];
    end
end

fprintf('\nTypical peak to peak deflection, w/h\n');
fprintf(' time [s]    test   model\n');
for t_start = 2 : 2 : floor(t_end)-2
    idx = t_m >= t_start & t_m < t_start + 1;
    fprintf('  %2d-%2d    %5.1f   %5.1f\n', t_start, t_start + 1, ...
        median(diff(measured(idx,:), 1, 2)), median(diff(model(idx,:), 1, 2)));
end

figure('Color', 'w');
hold on; box on;
fill([t_m; flipud(t_m)], [measured(:,1); flipud(measured(:,2))], [0.7 0.7 0.7], ...
    'EdgeColor', 'none', 'DisplayName', 'Measured');
plot(t_m, model(:,1), 'Color', [0 0.45 0.74], 'LineWidth', 2, 'HandleVisibility', 'off');
plot(t_m, model(:,2), 'Color', [0 0.45 0.74], 'LineWidth', 2, 'DisplayName', 'Model');
xlim([0 t_end]);
xlabel('$t \; [sec]$', 'Interpreter', 'latex', 'FontSize', 18);
ylabel('$w/h$', 'Interpreter', 'latex', 'FontSize', 18);
legend('Location', 'northwest');
