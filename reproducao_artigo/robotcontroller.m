function [sys, x0, str, ts] = robotcontroller(t, x, u, flag)
% S-Function (Level-1) do controlador LPV H-infinito com alocação de polos
% Referência: Seção 2.3 (Eqs. 16-20) e Seção 4 do artigo

switch flag
    case 0
        [sys, x0, str, ts] = mdlInitializeSizes();

    case 3
        sys = mdlOutputs(u);

    case {1, 2, 4, 9}
        sys = [];

    otherwise
        error('robotcontroller:UnhandledFlag', ...
            'Unhandled flag = %d.', flag);
end

end

% =========================================================================
% Inicialização
% =========================================================================
function [sys, x0, str, ts] = mdlInitializeSizes()
sizes = simsizes;

sizes.NumContStates  = 0;
sizes.NumDiscStates  = 0;
sizes.NumOutputs     = 2;
sizes.NumInputs      = 13;
sizes.DirFeedthrough = 1;
sizes.NumSampleTimes = 1;

sys = simsizes(sizes);
x0 = [];
str = [];
ts  = [0 0];
end

% =========================================================================
% Lei de controle LPV H-infinito
% =========================================================================
function sys = mdlOutputs(u)
u = real(u(:));

if numel(u) ~= 13
    error('robotcontroller:InvalidInputSize', ...
        'A entrada deve ter 13 elementos.');
end

if any(~isfinite(u))
    idx = find(~isfinite(u), 1, 'first');
    error('robotcontroller:NonFiniteInput', ...
        'Entrada inválida em u(%d) = %g.', idx, u(idx));
end

% 1. Sinais medidos
xF  = u(1);
dxF = u(2);
yF  = u(4);
dyF = u(5);

% 2. Referências
xd   = u(7);
dxd  = u(8);
ddxd = u(9);
yd   = u(10);
dyd  = u(11);
ddyd = u(12);

% 3. Ângulo de orientação

% Limita theta ao intervalo usado na interpolação LPV
theta_min = 0;
theta_max = 2*pi;
theta = mod(u(13), 2*pi);
%theta = u(13);   % contínua, sem wrap


% 4. Erros
e  = [xd - xF;
    yd - yF];
de = [dxd - dxF;
    dyd - dyF];

x_state = [e; de + e];

% 5. Ganhos nos vértices
K1 = [-13.8323,  10.4882,  -2.6317,   2.1816;
       -2.5738, -21.7760,  -0.7221,  -4.0838];

K2 = [-611.7131,  604.7814, -160.4825,  209.8870;
      -439.3098, -705.9272, -156.5334, -217.6792];

% 6. Interpolação LPV
rho1 = (theta_max - theta) / (theta_max - theta_min);
rho2 = 1 - rho1;

rho1 = min(max(rho1, 0), 1);
rho2 = min(max(rho2, 0), 1);

K = rho1 * K1 + rho2 * K2;

u_ctrl = - K * x_state;

% 7. Compensação não-linear
m  = 8;
r  = 0.019;
L  = 0.75 / 2;
d  = 0.037;
J0 = 0.015;

m11 = (m * r^2) / 4 + (J0 * r^2) / (4 * L^2);
m12 = (m * r^2) / 4 - (J0 * r^2) / (4 * L^2);
M1  = [m11, m12;
       m12, m11];

c = cos(theta);
s = sin(theta);

J = [(r/2) * c + (d * r / (2 * L)) * s,  (r/2) * c - (d * r / (2 * L)) * s;
     (r/2) * s - (d * r / (2 * L)) * c,  (r/2) * s + (d * r / (2 * L)) * c];

if rcond(J) < 1e-12
    error('robotcontroller:SingularJacobian', ...
        'A Jacobiana está mal condicionada para theta = %.6g rad.', theta);
end

dtheta = (-dxF * s + dyF * c) / d;

dJ = dtheta * [-(r/2) * s + (d * r / (2 * L)) * c, -(r/2) * s - (d * r / (2 * L)) * c;
                (r/2) * c + (d * r / (2 * L)) * s,  (r/2) * c - (d * r / (2 * L)) * s];

M2 = M1 / J;
V2 = -((M1 / J) * dJ) / J;


dq1d  = [dxd; dyd];
ddq1d = [ddxd; ddyd];

tau = u_ctrl + M2 * ddq1d + V2 * dq1d;

% Satura para evitar explosões numéricas no sinal de torque
tauMax = 1e5;
tau = max(min(real(tau), tauMax), -tauMax);

if any(~isfinite(tau))
    error('robotcontroller:InvalidTorque', ...
        'Torque não finito calculado pelo controlador.');
end

sys = tau(:);
end
