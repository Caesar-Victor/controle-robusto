%% pendulo_parametros.m
% Parâmetros do pêndulo invertido sobre carrinho, do domínio Omega do
% modelo TS e da simulação/animação. Executar no workspace base.
%
% Estados: x = [x; dx/dt; theta; dtheta/dt]   (theta = 0 -> haste para cima)
% Entrada: u = F [N]

%% Parâmetros físicos (editáveis)
M  = 1.5;      % massa do carrinho [kg]
m  = 0.3;      % massa da haste [kg]
b  = 0.1;      % atrito viscoso do carrinho [N/(m/s)]
l  = 0.3;      % distância do pivô ao centro de massa da haste [m]
I  = m*l*l/3;    % momento de inércia da haste (centro de massa) [kg m^2]
g  = 9.81;     % gravidade [m/s^2]

%% Domínio Omega onde o modelo TS é exato
thMax = pi/3;  % |x3| <= thMax [rad]
wMax  = 5;     % |x4| <= wMax  [rad/s]

% vetor de parâmetros usado pelos blocos do Simulink (não alterar a ordem)
par = [M m b l I g thMax wMax];

%% Simulação
x0      = [0; 0; 0.1; 0];  % condição inicial
Tpasso  = 1e-4;            % passo fixo do integrador (ode4) [s]
Ts_ctrl = 1e-3;            % período de amostragem do controlador PDC [s]
Tanim   = 1/40;            % período de comunicação com a animação [s]
Umax    = 50;              % saturação da força [N]

%% Referência e distúrbios (animação)
tauRef = 0.3;              % constante de tempo do pré-filtro da referência [s]
refMax = 1.5;              % faixa da referência do mouse: |ref| <= refMax [m]
Tpulso = 0.1;              % duração do pulso de força de cada clique [s]
anim   = [refMax Tpulso];
