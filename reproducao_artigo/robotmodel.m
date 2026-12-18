function [sys, x0, str, ts] = robotmodel(t, x, u, flag)
% S-Function (Level-1) do modelo dinâmico não-holonômico do robô móvel
% Estados:  [xF; yF; dxF; dyF]
% Entradas: [tau_l; tau_r; theta]

switch flag
    case 0
        [sys, x0, str, ts] = mdlInitializeSizes();
    case 1
        sys = mdlDerivatives(x, u);
    case 3
        sys = mdlOutputs(x);
    case {2, 4, 9}
        sys = [];
    otherwise
        error('robotmodel:UnhandledFlag', 'Unhandled flag = %d.', flag);
end

end

% =========================================================================
% Inicialização
% =========================================================================
function [sys, x0, str, ts] = mdlInitializeSizes()
sizes = simsizes;

sizes.NumContStates  = 4;
sizes.NumDiscStates  = 0;
sizes.NumOutputs     = 4;
sizes.NumInputs      = 3;
sizes.DirFeedthrough = 0;
sizes.NumSampleTimes = 1;

sys = simsizes(sizes);

x0 = [2; 2; 0; 0];
str = [];
ts  = [0 0];
end

% =========================================================================
% Derivadas dos estados
% =========================================================================
function sys = mdlDerivatives(x, u)
x = real(x(:));
u = real(u(:));

if numel(x) ~= 4
    error('robotmodel:InvalidStateSize', ...
        'O vetor de estados deve ter 4 elementos.');
end

if numel(u) ~= 3
    error('robotmodel:InvalidInputSize', ...
        'A entrada deve ter 3 elementos: [tau_l; tau_r; theta].');
end

if any(~isfinite(x))
    error('robotmodel:NonFiniteState', ...
        'Estado inválido em x = [%g %g %g %g].', x(1), x(2), x(3), x(4));
end

if any(~isfinite(u))
    error('robotmodel:NonFiniteInput', ...
        'Entrada inválida em u = [%g %g %g].', u(1), u(2), u(3));
end


% Parâmetros físicos
m  = 8;
r  = 0.019;
L  = 0.75 / 2;
d  = 0.037;
J0 = 0.015;

% Estados
dxF = x(3);
dyF = x(4);
dq1 = [dxF; dyF];

% Entradas
tau   = u(1:2);
theta = u(3);

c = cos(theta);
s = sin(theta);

if abs(d) < eps
    error('robotmodel:InvalidParameter', ...
        'O parâmetro d não pode ser zero.');
end

% Matriz de inércia reduzida M1
m11 = (m * r^2) / 4 + (J0 * r^2) / (4 * L^2);
m12 = (m * r^2) / 4 - (J0 * r^2) / (4 * L^2);
M1  = [m11, m12;
       m12, m11];

% Jacobiana J(theta)
jr = (d * r) / (2 * L);
J = [(r/2) * c + jr * s,  (r/2) * c - jr * s;
     (r/2) * s - jr * c,  (r/2) * s + jr * c];

if rcond(J) < 1e-12
    error('robotmodel:SingularJacobian', ...
        'A Jacobiana está mal condicionada para theta = %.6g rad.', theta);
end

% Velocidade angular dtheta
dtheta = (-dxF * s + dyF * c) / d;

% Derivada de J
dJ = dtheta * [-(r/2) * s + jr * c,  -(r/2) * s - jr * c;
                (r/2) * c + jr * s,   (r/2) * c - jr * s];

% Dinâmica no espaço da tarefa
M2 = M1 / J;
V2 = -((M1 / J) * dJ) / J;

rhs  = tau - V2 * dq1;
ddq1 = M2 \ rhs;
ddq1 = ddq1(:);

if numel(ddq1) ~= 2 || any(~isfinite(ddq1))
    error('robotmodel:InvalidDerivative', ...
        'Falha ao calcular as acelerações do robô.');
end

sys = zeros(4, 1);
sys(1) = dxF;
sys(2) = dyF;
sys(3) = ddq1(1);
sys(4) = ddq1(2);
sys = real(sys);
end

% =========================================================================
% Saídas do bloco
% =========================================================================
function sys = mdlOutputs(x)
x = real(x(:));

if numel(x) ~= 4
    error('robotmodel:InvalidOutputSize', ...
        'O vetor de saída deve ter 4 elementos.');
end

sys = x;
end
