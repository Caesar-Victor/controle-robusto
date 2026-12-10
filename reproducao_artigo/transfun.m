function [sys,x0,str,ts] = transfun(t,x,u,flag)
% S-Function (Level-1) para cálculo do ângulo de orientação theta do robô
% Referência: Eq. (20) e Fig. 2 do artigo

switch flag
    case 0
        % Inicialização das dimensões do bloco
        [sys,x0,str,ts] = mdlInitializeSizes;

    case 3
        % Cálculo da saída theta a partir das velocidades [dxF; dyF]
        sys = mdlOutputs(u);

    case {1, 2, 4, 9}
        % Flags não utilizadas
        sys = [];

    otherwise
        error(['Unhandled flag = ', num2str(flag)]);
end

% =========================================================================
% Inicialização
% =========================================================================
function [sys,x0,str,ts] = mdlInitializeSizes
sizes = simsizes;

sizes.NumContStates  = 0;   % Bloco puramente algébrico (sem estados contínuos)
sizes.NumDiscStates  = 0;   % Sem estados discretos
sizes.NumOutputs     = 1;   % Saída: ângulo theta (rad)
sizes.NumInputs      = 2;   % Entradas: u(1) = dxF, u(2) = dyF
sizes.DirFeedthrough = 1;   % OBRIGATÓRIO ser 1, pois a saída depende diretamente de u
sizes.NumSampleTimes = 1;   % 1 taxa de amostragem

sys = simsizes(sizes);
x0  = [];
str = [];
ts  = [0 0];                % Tempo contínuo

% =========================================================================
% Saída do bloco
% =========================================================================
function sys = mdlOutputs(u)
u = real(u(:));

if numel(u) ~= 2
    error('transfun:InvalidInputSize', ...
        'A entrada deve ter 2 elementos: [dxF; dyF].');
end

dxF = u(1);
dyF = u(2);

% Ângulo robusto em todos os quadrantes
%theta = mod(atan2(dyF, dxF), 2*pi);
if abs(dxF) < eps
    if dyF > 0
        theta = pi/2;
    elseif dyF < 0
        theta = -pi/2;
    else
        theta = 0;
    end
else
    theta = atan(dyF / dxF);
end

sys = real(theta);