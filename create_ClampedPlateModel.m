%% Panel
a = 0.300;                   % length, along the flow [m]
b = 0.200;                   % width [m]
h = 0.307e-3;                % thickness [m]

E       = 200e9;
nu      = 0.3;
rho_m   = 7900;
alpha_T = 16e-6;             % thermal expansion [1/K]
m_s = h * rho_m;
D   = E * h^3 / (12 * (1-nu^2));
C_m = E * h / (1-nu^2);      % membrane stiffness

% Tension left in the panel when it was welded to its frame [Pa].
% Set so that modes 1 and 3 match the vibration peaks measured before flutter
% (295 and 403 Hz, one second into the run).
sigma_x = 31.49e6;
sigma_y = 95.87e6;

zeta = 0.001;                % structural damping, assumed

%% Modes and integration grid
% 12 modes along the flow and 3 across it, only those symmetric in y
[my, mx] = meshgrid([1 3 5], 1:12);
modeOrder_w = sortrows([mx(:), my(:)]);
NModes_w = 18;               % natural modes kept in the time marching

integrationPoints = 200;
[xMesh, yMesh] = meshgrid(linspace(0, a, integrationPoints), ...
                          linspace(-b/2, b/2, integrationPoints));
x = xMesh(:).';
y = yMesh(:).';

% trapezoidal rule. integrate(f,g) gives the integral of f_n * g_i for all n, i
weights = ones(integrationPoints);
weights([1 end],:) = weights([1 end],:) / 2;
weights(:,[1 end]) = weights(:,[1 end]) / 2;
weights   = weights(:).' * (a * b / (integrationPoints-1)^2);
integrate = @(f, g) (f .* weights) * g.';

%% Mass and stiffness
shape = @(dx, dy) clamped_shapes(x, y, a, b, modeOrder_w, dx, dy);

struct_mat_M = m_s * integrate(shape(0,0), shape(0,0));
struct_mat_K = D * integrate(shape(0,0), shape(4,0) + 2*shape(2,2) + shape(0,4)) ...
    - h * integrate(shape(0,0), sigma_x * shape(2,0) + sigma_y * shape(0,2));

% natural modes, scaled to a unit modal mass
[V_nat, omega_sq] = eig((struct_mat_K + struct_mat_K.') / 2, ...
                        (struct_mat_M + struct_mat_M.') / 2);
[omega_sq, idx_sort] = sort(diag(omega_sq));
omega_n = sqrt(omega_sq(1:NModes_w));
V_nat   = V_nat(:, idx_sort(1:NModes_w));
V_nat   = V_nat ./ sqrt(diag(V_nat.' * struct_mat_M * V_nat)).';

psi_w    = V_nat.' * shape(0,0);
psi_w_x  = V_nat.' * shape(1,0);
psi_w_y  = V_nat.' * shape(0,1);
psi_w_at = @(x, y) V_nat.' * clamped_shapes(x, y, a, b, modeOrder_w, 0, 0);

struct_mat_Minv = eye(NModes_w);
struct_mat_K    = diag(omega_n.^2);
struct_mat_C    = diag(2 * zeta * omega_n);

%% Loads
struct_mat_Q = psi_w * weights.';                        % per 1 Pa of pressure
struct_mat_Aw_not_scaled    = integrate(psi_w, psi_w_x);
struct_mat_Awdot_not_scaled = integrate(psi_w, psi_w);

% The frame keeps the hot panel from expanding. The compression lowers the
% stiffness, per 1 K of heating.
struct_mat_Kth = E * h * alpha_T / (1-nu) * ...
    integrate(psi_w, V_nat.' * (shape(2,0) + shape(0,2)));

%% Stretching
% u and v are sines, so they vanish on the edges
[ny, nx] = meshgrid(1:8, 1:24);
kx = pi * nx(:) / a;
ky = pi * ny(:) / b;
psi_uv_x = kx .* cos(kx .* x) .* sin(ky .* (y + b/2));
psi_uv_y = ky .* sin(kx .* x) .* cos(ky .* (y + b/2));

G   = (1-nu) / 2;
Ixx = integrate(psi_uv_x, psi_uv_x);
Iyy = integrate(psi_uv_y, psi_uv_y);
Ixy = integrate(psi_uv_x, psi_uv_y);
struct_mat_A = C_m * [Ixx + G*Iyy,       nu*Ixy + G*Ixy.'; ...
                      nu*Ixy.' + G*Ixy,  Iyy + G*Ixx];

% membrane strains and forces for each pair of modes (i,k)
[k_pair, i_pair] = meshgrid(1:NModes_w, 1:NModes_w);
i = i_pair(:);
k = k_pair(:);
exx = psi_w_x(i,:) .* psi_w_x(k,:) / 2;
eyy = psi_w_y(i,:) .* psi_w_y(k,:) / 2;
gxy = (psi_w_x(i,:) .* psi_w_y(k,:) + psi_w_y(i,:) .* psi_w_x(k,:)) / 2;
Nxx = C_m * (exx + nu * eyy);
Nyy = C_m * (eyy + nu * exx);
Nxy = C_m * G * gxy;

% solve for u and v, and put them back into the equation of w
struct_mat_B  = [integrate(psi_uv_x, Nxx) + integrate(psi_uv_y, Nxy); ...
                 integrate(psi_uv_y, Nyy) + integrate(psi_uv_x, Nxy)];
struct_mat_L2 = 2 * struct_mat_B.' * (struct_mat_A \ struct_mat_B) ...
    - 2 * (integrate(exx, Nxx) + integrate(eyy, Nyy) + integrate(gxy, Nxy));
struct_mat_L2 = reshape(struct_mat_L2, NModes_w, NModes_w, NModes_w, NModes_w);


function psi = clamped_shapes(x, y, a, b, modeOrder, dx, dy)
    % X(x)*Y(y) for each mode, or its derivative (dx,dy). One row per mode
    psi = clamped_beam(x, a, modeOrder(:,1), dx) .* clamped_beam(y + b/2, b, modeOrder(:,2), dy);
end

function X = clamped_beam(x, L, m, d)
    % d-th derivative of sin(pi x/L) * sin(m pi x/L)
    % the deflection and the slope are both zero at the edges
    k1 = (m-1) * pi / L;
    k2 = (m+1) * pi / L;
    X = (k1.^d .* cos(k1 .* x + d*pi/2) - k2.^d .* cos(k2 .* x + d*pi/2)) / 2;
end
