%% Export the MATLAB run for visualization (called by analysis_DLRPanel.m)
% The Python visualizer receives the computed histories and the actual natural
% mode shapes, rather than reconstructing a second structural/aeroelastic model.
sensor_x = 0.155;
sensor_y = 0;                       % MATLAB y is centered on the panel
x_grid = linspace(0, a, 49);
y_grid = linspace(-b/2, b/2, 31);
[X_grid, Y_grid] = meshgrid(x_grid, y_grid);
psi_grid = psi_w_at(X_grid(:).', Y_grid(:).');
psi_sensor = psi_w_at(sensor_x, sensor_y);

% Small vibrations about the static deflection, with the same matrices and
% nonlinear residual as the time marching. Stop at the first instability.
t_linear = (0:0.02:6).';
k_linear = nan(numel(t_linear), 3);
growth = nan(size(t_linear));
C_flow = struct_mat_C + struct_mat_Awdot;
q_static = zeros(NModes_w, 1);
options = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-8, 'StepTolerance', 1e-10);
for ii = 1:numel(t_linear)
    ti = t_linear(ii);
    K_hot = struct_mat_K + struct_mat_Kth * interp1(t_in, dT, ti);
    F_static = struct_mat_Q * interp1(t_in, dp, ti);
    residual = @(q) static_residual(q, NModes_w, struct_mat_Minv, K_hot, ...
        struct_mat_L2, struct_mat_Aw, C_flow, F_static);
    [q_static, r, flag] = fsolve(residual, q_static, options);
    if flag <= 0 && norm(r, inf) > 1e-5
        error('Static equilibrium failed at t = %.2f s.', ti);
    end
    % Differentiate the actual RHS so the modal analysis uses the same cubic
    % terms as the nonlinear simulation.
    J = zeros(NModes_w);
    for jj = 1:NModes_w
        dq = zeros(NModes_w,1);
        dq(jj) = 1e-6;
        J(:,jj) = (residual(q_static+dq)-residual(q_static-dq))/(2e-6);
    end
    s = eig([zeros(NModes_w), eye(NModes_w); J, -struct_mat_Minv*C_flow]);
    s = s(imag(s) > 1);
    [~, ix] = sort(imag(s));
    s = s(ix);
    k_linear(ii,:) = imag(s(1:3)).' * a/Uinf;
    growth(ii) = max(real(s));
    if growth(ii) > 0
        break
    end
end
t_linear = t_linear(1:ii);
k_linear = k_linear(1:ii,:);
growth = growth(1:ii);
if growth(end) <= 0
    error('No model flutter onset found in the first 6 seconds.');
end
model_onset = t_linear(end);

% Include the initial state, so Python samples use the exact MATLAB time grid.
t_sim = [0; t_out];
q_sim = [zeros(1,NModes_w); q_out];
t_temperature = t_in;
temperature_rise = dT;
mach = Minf;
velocity = Uinf;
save(fullfile(fileparts(mfilename('fullpath')), 'animation', 'matlab_results.mat'), ...
    'a', 'b', 'h', 'mach', 'velocity', 'sensor_x', 'sensor_y', ...
    'x_grid', 'y_grid', 'psi_grid', 'psi_sensor', 't_sim', 'q_sim', ...
    't_temperature', 'temperature_rise', 't_linear', 'k_linear', ...
    'growth', 'model_onset', '-v7');
fprintf('Exported MATLAB animation results (linear instability at %.2f s).\n', model_onset);

function r = static_residual(q, n, M_inv, K, L2, Aw, C, F)
    f = rhs_func_aero([q; zeros(n,1)], n, M_inv, K, L2, Aw, C, F);
    r = f(n+1:end);
end
