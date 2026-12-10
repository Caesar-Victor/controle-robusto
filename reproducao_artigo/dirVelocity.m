function [sys,x0,str,ts] = dirVelocity(t,x,u,flag)
% S-Function (Level-1) para geração da trajetória de referência circular
% Referência: Seção 4 / Fig. 3 do artigo

switch flag
    case 0
        % Inicialização das dimensões do bloco
        [sys,x0,str,ts] = mdlInitializeSizes;

    case 3
        % Cálculo das saídas a cada instante t
        sys = mdlOutputs(t);

    case {1, 2, 4, 9}
        % Flags não utilizadas (derivadas, estados discretos, próximo hit, fim)
        sys = [];

    otherwise
        error(['Unhandled flag = ', num2str(flag)]);
end

% =========================================================================
% Inicialização
% =========================================================================
function [sys,x0,str,ts] = mdlInitializeSizes
sizes = simsizes;

sizes.NumContStates  = 0;   % Não possui estados contínuos (integradores)
sizes.NumDiscStates  = 0;   % Não possui estados discretos
sizes.NumOutputs     = 2;   % Saídas: [xd; yd]
sizes.NumInputs      = 0;   % Nenhuma entrada externa (usa o tempo t)
sizes.DirFeedthrough = 0;   % Não há passagem direta de entrada para saída
sizes.NumSampleTimes = 1;   % Apenas 1 taxa de amostragem

sys = simsizes(sizes);
x0  = [];                   % Sem condições iniciais
str = [];                   % Reservado pelo Simulink (sempre vazio)
ts  = [0 0];                % Tempo contínuo [período=0, offset=0]

% =========================================================================
% Saídas do bloco
% =========================================================================
function sys = mdlOutputs(t)
xd = cos(t);
yd = sin(t);
sys = [xd; yd];