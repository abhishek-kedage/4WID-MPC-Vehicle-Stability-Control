function [dT_opt, T_cmd, info] = mpc_torque_allocator( ...
            M_demand, Vx, omega, Fz, T_prev, y_prev, dx_prev, params)
%#codegen
% MPC_TORQUE_ALLOCATOR  Middle-layer MPC for 4WID-EV torque distribution.
% Codegen-compatible, Optimization-Toolbox-free implementation of the
% QP-based torque allocator of Zha et al. (SAE Int. J. Veh. Dyn., Stab.,
% NVH 5(2):191-204, 2021).
%
% Changes vs. the original for Simulink MATLAB Function block use:
%   1. Replaced c2d(ss(...)) with analytical ZOH discretization
%      (valid because Ac and Bc are diagonal for this slip model).
%   2. Replaced quadprog/optimoptions with solve_mpc_qp.m (Hildreth's
%      dual method). No Optimization Toolbox needed.
%   3. Replaced cell array CAkB with a 2-D matrix.
%   4. Preallocated Ain / bin instead of growing them in loops.
%
% Requires solve_mpc_qp.m to be on the MATLAB path (same folder as
% the Simulink model is fine).

% ---------------- Unpack ------------------------------------------------
m    = params.m;
R    = params.R;
J    = params.J;
tr   = params.tr;
Tmax = params.Tmax;
Ts   = params.Ts;
Np   = params.Np;
Nc   = params.Nc;

Vx = max(Vx, params.Vx_min);    % protect 1/Vx at low speed

% ---------- 1. Tyre longitudinal stiffness lambda_xi (Eq. 13-14) --------
dfz  = (Fz - params.Fz0) / params.Fz0;
lamx = Fz .* (params.Pkx1 + params.Pkx2 .* dfz) .* exp(params.Pkx3 .* dfz);

% ---------- 2. Continuous-time linearised model (diagonal Ac, Bc) -------
Ac_diag = zeros(4,1);
Bc_diag = zeros(4,1);
for i = 1:4
    Ac_diag(i) = -(m*Vx*R^2 + 4*omega(i)*R*J) * lamx(i) / (m * J * Vx^2);
    Bc_diag(i) =  R / (J * Vx);
end
% y = (tr/2) * ( -Fx_fl + Fx_fr - Fx_rl + Fx_rr ),  Fx_i = lamx_i * S_i
C = (tr/2) * [-lamx(1),  lamx(2), -lamx(3),  lamx(4)];

% ---------- 3. Analytical ZOH discretisation (diagonal system) ----------
%   x_dot = a*x + b*u  ===>  x(k+1) = exp(a*Ts)*x(k) + ((exp(a*Ts)-1)/a)*b*u(k)
A = zeros(4,4);
B = zeros(4,4);
for i = 1:4
    a   = Ac_diag(i);
    b   = Bc_diag(i);
    eat = exp(a*Ts);
    A(i,i) = eat;
    if abs(a) > 1e-9
        B(i,i) = (eat - 1) / a * b;
    else
        B(i,i) = Ts * b;           % first-order fallback
    end
end

% ---------- 4. Build prediction matrices Sc, Zc, Iy (Eq. 20) ------------
n  = 4;    nu = 4;
Sc = zeros(Np, n);
Zc = zeros(Np, nu*Nc);
Iy = ones(Np, 1);

% Pre-compute C * A^(k-1) * B for k = 1..Np (rows of a 2-D matrix)
CAkB = zeros(Np, nu);
Ap   = eye(n);                     % A^0
for k = 1:Np
    CAkB(k, :) = C * Ap * B;       % 1 x nu
    Ap = Ap * A;                   % now A^k
end

% Sc: row i = sum_{j=1..i} C * A^j
sumCAj = zeros(1, n);
Ap     = eye(n);
for i = 1:Np
    Ap     = Ap * A;               % A^i
    sumCAj = sumCAj + C * Ap;
    Sc(i,:) = sumCAj;
end

% Zc: block row i, block col j  (j <= min(i,Nc)) = sum_{k=1..(i-j+1)} C*A^(k-1)*B
for i = 1:Np
    for j = 1:min(i, Nc)
        blk = zeros(1, nu);
        for k = 1:(i-j+1)
            blk = blk + CAkB(k, :);
        end
        Zc(i, (j-1)*nu + (1:nu)) = blk;
    end
end

% ---------- 5. Reference sequence --------------------------------------
Rref = M_demand * ones(Np, 1);

% ---------- 6. QP cost  min 1/2 DU'H DU + f'DU  (Eq. 21 -> 23) ----------
P = params.wY * eye(Np);
E = params.wU * eye(nu*Nc);

Ep = Rref - Sc*dx_prev - Iy*y_prev;            % Eq. (22)
Hq = 2*(Zc' * (P'*P) * Zc + E'*E);
Hq = (Hq + Hq')/2;                             % enforce symmetry
fq = -2 * Zc' * (P'*P) * Ep;

% ---------- 7. Inequality constraints -----------------------------------
n_ineq = 2*Nc*nu + 2*n;
Ain = zeros(n_ineq, nu*Nc);
bin = zeros(n_ineq, 1);

row = 0;
% (a) Cumulative torque bounds across the control horizon
for j = 1:Nc
    Mcum = zeros(nu, nu*Nc);
    for k = 1:j
        Mcum(:, (k-1)*nu + (1:nu)) = eye(nu);
    end
    Ain(row+1:row+nu, :) =  Mcum;   bin(row+1:row+nu) = Tmax - T_prev;  row = row + nu;
    Ain(row+1:row+nu, :) = -Mcum;   bin(row+1:row+nu) = Tmax + T_prev;  row = row + nu;
end

% (c) One-step-ahead slip bound: S(k+1) = Sk + A*dx_prev + B*DU_1
Sk   = (omega.*R - Vx) ./ Vx;
BDU  = zeros(n, nu*Nc);
BDU(:, 1:nu) = B;
base = Sk + A*dx_prev;

Ain(row+1:row+n, :) =  BDU;    bin(row+1:row+n) =  params.Smax - base;   row = row + n;
Ain(row+1:row+n, :) = -BDU;    bin(row+1:row+n) = -(params.Smin - base);

% (b) Box bounds on DU (rate limit)
lb = -params.dTmax * ones(nu*Nc, 1);
ub =  params.dTmax * ones(nu*Nc, 1);

% ---------- 8. Solve QP (toolbox-free, codegen-native) ------------------
[DU, ef, fv] = solve_mpc_qp(Hq, fq, Ain, bin, lb, ub);

if ef > 0
    dT_opt = DU(1:nu);
else
    dT_opt = zeros(nu, 1);          % safe fallback
end

T_cmd = T_prev + dT_opt;
% Final clamp in case of numerical drift
T_cmd = min(max(T_cmd, -Tmax), Tmax);

info = struct('exitflag', double(ef), ...
              'fval',     double(fv), ...
              'condH',    cond(Hq));
end
