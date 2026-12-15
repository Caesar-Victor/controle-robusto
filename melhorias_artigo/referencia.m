function varargout = melhorias_lpv(mode, u)
% MELHORIAS_LPV  Versão melhorada do controlador LPV-H-inf (robô móvel não holonômico).
%  - Erro no referencial do robô: z = blkdiag(R(th)',R(th)')*x  => B constante
%  - Único parâmetro variante: omega = theta_dot (A afim em omega)
%  - LMIs com termos cruzados (i,j) e X comum
%  - theta integrado como 5º estado da planta
%  - min gamma; depois min ||K|| (convexo); D-estabilidade Re < -alpha
% Uso:  clear functions; melhorias_lpv

if nargin == 0, mode = 'run'; end
switch mode
    case 'run',   run_all();
    case 'ref',   varargout{1} = ref_fcn(u);
    case 'plant', varargout{1} = plant_fcn(u);
    case 'ctrl',  varargout{1} = ctrl_core(u(1:5), u(6:11), 'new');
end
end

% ======================================================================
function run_all()
clc; close all;
opt.alpha      = 2;
opt.omegaRange = [0.5 1.5];   % faixa de theta_dot usada na síntese ([1 1] = hipótese do artigo)
opt.eta        = 1;           % X >= eta*I
opt.xMax       = 1e3;
opt.gammaSlack = 0.25;
opt.solver     = 'sedumi';
opt.x0         = [2; 2; 0; 0; 0];   % [xF yF dxF dyF theta]
opt.tf         = 10;

G = synth(opt);
save('melhorias_gains.mat','G');

Pp.K1 = [-13.8323 10.4882 -2.6317 2.1816; -2.5738 -21.7760 -0.7221 -4.0838];
Pp.K2 = [-611.7131 604.7814 -160.4825 209.8870; -439.3098 -705.9272 -156.5334 -217.6792];
save('melhorias_gains_paper.mat','Pp');

verify(G, Pp, opt);
compare_sim(opt);
build_and_run_simulink(opt);
end

% ======================================================================
function P = params()
P.m = 8; P.r = 0.019; P.L = 0.75/2; P.d = 0.037; P.J0 = 0.015;
P.jr = P.d*P.r/(2*P.L);
m11 = (P.m*P.r^2)/4 + (P.J0*P.r^2)/(4*P.L^2);
m12 = (P.m*P.r^2)/4 - (P.J0*P.r^2)/(4*P.L^2);
P.M1 = [m11 m12; m12 m11];
end

function J = Jac(P, c, s)
J = (P.r/2)*[c c; s s] + P.jr*[s -s; -c c];
end

function A = AmatX(w)   % referencial inercial (usado só para os ganhos do artigo)
R90 = [0 -1; 1 0];
A = [-eye(2), eye(2); -w*R90 - eye(2), w*R90 + eye(2)];
end

function A = AmatB(w)   % referencial do robô
R90 = [0 -1; 1 0];
N = w*R90;
A = [-(N+eye(2)), eye(2); -(N+eye(2)), eye(2)];
end

function B = Bbody(P)   % constante
B = [zeros(2); Jac(P,1,0)/P.M1];
end

% ======================================================================
function G = synth(opt)
P = params();
ws = unique(opt.omegaRange(:)');
Nv = numel(ws);
Av = cell(1,Nv); Bv = cell(1,Nv);
for i = 1:Nv, Av{i} = AmatB(ws(i)); Bv{i} = Bbody(P); end
Bw = [zeros(2); eye(2)];  Cz = [eye(2) zeros(2)];
He = @(M) M + M';
eps_ = 1e-7;

X = sdpvar(4,4,'symmetric');
H = cell(1,Nv); for j = 1:Nv, H{j} = sdpvar(2,4,'full'); end
gam = sdpvar(1); t = sdpvar(1);

Pij = @(i,j) He(Av{i}*X + Bv{i}*H{j}) + 2*opt.alpha*X;
Tij = @(i,j,g) [He(Av{i}*X + Bv{i}*H{j}), Bw, X*Cz'; ...
                Bw', -g*eye(2), zeros(2); ...
                Cz*X, zeros(2), -g*eye(2)];

base = [X >= opt.eta*eye(4), X <= opt.xMax*eye(4)];
for i = 1:Nv
    base = [base, Pij(i,i) <= -eps_*eye(4)];                           %#ok<AGROW>
    for j = i+1:Nv
        base = [base, Pij(i,j) + Pij(j,i) <= -eps_*eye(4)];            %#ok<AGROW>
    end
end

ops = sdpsettings('solver', opt.solver, 'verbose', 0);

s1 = optimize([base, local_hinf(Nv, Tij, gam, eps_)], gam, ops);
if s1.problem ~= 0, error('Estágio 1 falhou: %s', yalmiperror(s1.problem)); end
gStar = value(gam);
fprintf('gamma minimo (estagio 1) = %.4f\n', gStar);

gMax = (1 + opt.gammaSlack)*gStar;
Cg = [];
for j = 1:Nv, Cg = [Cg, [t*eye(2), H{j}; H{j}', eye(4)] >= 0]; end     %#ok<AGROW>
s2 = optimize([base, local_hinf(Nv, Tij, gMax, eps_), Cg], t, ops);
if s2.problem ~= 0, error('Estágio 2 falhou: %s', yalmiperror(s2.problem)); end

Xv = value(X);
G.K = zeros(2,4,Nv);
for j = 1:Nv, G.K(:,:,j) = value(H{j})/Xv; end
G.ws = ws; G.gamma = gMax; G.gammaStar = gStar; G.alpha = opt.alpha;
for j = 1:Nv, fprintf('||K(w=%.2f)|| = %.3f\n', ws(j), norm(G.K(:,:,j))); end
end

function C = local_hinf(Nv, Tij, g, eps_)
C = [];
n = size(Tij(1,1,g),1);
for i = 1:Nv
    C = [C, Tij(i,i,g) <= -eps_*eye(n)];                               %#ok<AGROW>
    for j = i+1:Nv
        C = [C, Tij(i,j,g) + Tij(j,i,g) <= -eps_*eye(n)];              %#ok<AGROW>
    end
end
end

% ======================================================================
function K = sched_new(G, om)
ws = G.ws;
if numel(ws) == 1
    K = G.K(:,:,1);
else
    lam = min(max((om - ws(1))/(ws(2) - ws(1)), 0), 1);
    K = (1-lam)*G.K(:,:,1) + lam*G.K(:,:,2);
end
end

function K = sched_paper(Pp, th)
th = mod(th, 2*pi);
r1 = (2*pi - th)/(2*pi); r2 = 1 - r1;
K = r1*Pp.K1 + r2*Pp.K2;
end

% ======================================================================
function verify(G, Pp, opt)
P = params();
wg = linspace(-3, 3, 25);
Bb = Bbody(P);

% --- novo (referencial do robô; independe de theta)
maxRe = -inf; maxK = 0; maxH = NaN;
for w = wg
    K = sched_new(G, w);
    maxRe = max(maxRe, max(real(eig(AmatB(w) + Bb*K))));
    maxK = max(maxK, norm(K));
end
try
    maxH = 0;
    for w = linspace(G.ws(1), G.ws(end), 7)
        sys = ss(AmatB(w) + Bb*sched_new(G,w), [zeros(2); eye(2)], [eye(2) zeros(2)], 0);
        maxH = max(maxH, norm(sys, inf));
    end
catch
end
fprintf('\n=== Verificação ===\n');
fprintf('novo  : max Re(eig) (w em [-3,3]) = %.3f | max||K|| = %.2f | max||Twz||inf (w na faixa) = %.4f\n', maxRe, maxK, maxH);

% --- artigo (referencial inercial, depende de theta)
thg = linspace(0, 2*pi, 361);
maxRe = -inf; maxK = 0; maxH = 0;
for th = thg
    Bt = [zeros(2); Jac(P, cos(th), sin(th))/P.M1];
    K = sched_paper(Pp, th);
    for w = wg
        maxRe = max(maxRe, max(real(eig(AmatX(w) + Bt*K))));
    end
    maxK = max(maxK, norm(K));
    try
        sys = ss(AmatX(1) + Bt*K, [zeros(2); eye(2)], [eye(2) zeros(2)], 0);
        maxH = max(maxH, norm(sys, inf));
    catch
    end
end
fprintf('artigo: max Re(eig) (theta,w)       = %.3f | max||K|| = %.2f | max||Twz||inf (w=1)   = %.4f\n', maxRe, maxK, maxH);
fprintf('Meta: Re < -%.1f ; gamma garantido (novo) = %.4f ; gamma artigo = 0.2039\n', opt.alpha, G.gamma);
fprintf('Salto de K em theta=2*pi: novo = 0 (K nao depende de theta) ; artigo = %.2e\n', norm(Pp.K1 - Pp.K2));
end

% ======================================================================
function dx = plant_fcn(u)     % u = [x(5); tau(2)], x = [xF yF dxF dyF theta]
P = params();
x = u(1:5); tau = u(6:7);
dq = x(3:4); th = x(5);
c = cos(th); s = sin(th);
om = (-dq(1)*s + dq(2)*c)/P.d;
J  = Jac(P, c, s);
M2 = P.M1/J;
V2 = -M2*om*[0 -1; 1 0];
ddq = M2\(tau - V2*dq);
dx = [dq; ddq; om];
end

function y = ref_fcn(t)        % [xd dxd ddxd yd dyd ddyd]
y = [cos(t); -sin(t); -cos(t); sin(t); cos(t); -sin(t)];
end

function tau = ctrl_core(x, ref, sel)
persistent S
if isempty(S)
    a = load('melhorias_gains.mat'); b = load('melhorias_gains_paper.mat');
    S.new = a.G; S.paper = b.Pp;
end
P = params();
th = x(5); c = cos(th); s = sin(th);
dq = x(3:4);
om = (-dq(1)*s + dq(2)*c)/P.d;
x1 = [ref(1) - x(1); ref(4) - x(2)];
de = [ref(2) - x(3); ref(5) - x(4)];
x2 = de + x1;
if strcmp(sel,'new')
    Rt = [c s; -s c];
    z  = [Rt*x1; Rt*x2];
    uc = -sched_new(S.new, om)*z;          % B_real = -B_artigo
else
    uc = -sched_paper(S.paper, th)*[x1; x2];
end
J  = Jac(P, c, s);
M2 = P.M1/J;
V2 = -M2*om*[0 -1; 1 0];
tau = uc + M2*[ref(3); ref(6)] + V2*[ref(2); ref(5)];
end

% ======================================================================
function compare_sim(opt)
sels = {'new','paper'};
fig1 = figure('Name','Trajetoria'); hold on; axis equal; grid on;
plot(cos(0:0.01:2*pi), sin(0:0.01:2*pi), 'k--');
fig2 = figure('Name','Erro e torque');
for i = 1:2
    sel = sels{i};
    f = @(t,x) plant_fcn([x; ctrl_core(x, ref_fcn(t), sel)]);
    sol = ode15s(f, [0 opt.tf], opt.x0);
    t = linspace(0, opt.tf, 2000); X = deval(sol, t);
    tau = zeros(2,numel(t)); err = zeros(1,numel(t));
    for k = 1:numel(t)
        tau(:,k) = ctrl_core(X(:,k), ref_fcn(t(k)), sel);
        err(k) = norm([cos(t(k)) - X(1,k); sin(t(k)) - X(2,k)]);
    end
    figure(fig1); plot(X(1,:), X(2,:));
    figure(fig2);
    subplot(2,1,1); hold on; plot(t, err); grid on; ylabel('||erro||');
    subplot(2,1,2); hold on; plot(t, vecnorm(tau)); grid on; ylabel('||\tau||'); xlabel('t [s]');
    fprintf('[%s] |tau|max = %.1f | erro RMS (t>3s) = %.4f\n', sel, max(vecnorm(tau)), rms(err(t>3)));
end
figure(fig1); legend('ref','novo','artigo'); xlabel('x'); ylabel('y');
figure(fig2); subplot(2,1,1); legend('novo','artigo'); subplot(2,1,2); set(gca,'YScale','log');
end

% ======================================================================
function build_and_run_simulink(opt)
mdl = 'melhorias_lpv_sim';
assignin('base','x0_sim', opt.x0);
if bdIsLoaded(mdl), close_system(mdl, 0); end
new_system(mdl); open_system(mdl);

add_block('simulink/Sources/Clock',[mdl '/Clock'],'Position',[20 40 50 60]);
add_block('simulink/User-Defined Functions/Interpreted MATLAB Fcn',[mdl '/Ref'], ...
    'MATLABFcn','melhorias_lpv(''ref'',u)','OutputDimensions','6','Position',[90 30 230 70]);
add_block('simulink/Continuous/Integrator',[mdl '/Int'], ...
    'InitialCondition','x0_sim','Position',[560 120 600 160]);
add_block('simulink/Signal Routing/Mux',[mdl '/MuxC'],'Inputs','2','Position',[270 90 275 140]);
add_block('simulink/User-Defined Functions/Interpreted MATLAB Fcn',[mdl '/Ctrl'], ...
    'MATLABFcn','melhorias_lpv(''ctrl'',u)','OutputDimensions','2','Position',[310 90 430 140]);
add_block('simulink/Signal Routing/Mux',[mdl '/MuxP'],'Inputs','2','Position',[470 200 475 260]);
add_block('simulink/User-Defined Functions/Interpreted MATLAB Fcn',[mdl '/Plant'], ...
    'MATLABFcn','melhorias_lpv(''plant'',u)','OutputDimensions','5','Position',[510 210 630 260]);
vars = {'xlog','taulog','reflog'};
for k = 1:3
    add_block('simulink/Sinks/To Workspace',[mdl '/' vars{k}], ...
        'VariableName',vars{k},'SaveFormat','Array','Position',[700 40+60*k 780 70+60*k]);
end

add_line(mdl,'Clock/1','Ref/1');
add_line(mdl,'Int/1','MuxC/1');
add_line(mdl,'Ref/1','MuxC/2');
add_line(mdl,'MuxC/1','Ctrl/1');
add_line(mdl,'Int/1','MuxP/1');
add_line(mdl,'Ctrl/1','MuxP/2');
add_line(mdl,'MuxP/1','Plant/1');
add_line(mdl,'Plant/1','Int/1');
add_line(mdl,'Int/1','xlog/1');
add_line(mdl,'Ctrl/1','taulog/1');
add_line(mdl,'Ref/1','reflog/1');

set_param(mdl,'StopTime',num2str(opt.tf),'Solver','ode15s');
save_system(mdl, fullfile(pwd,[mdl '.slx']));

so = sim(mdl,'ReturnWorkspaceOutputs','on');
t = so.get('tout'); X = so.get('xlog'); tau = so.get('taulog'); R = so.get('reflog');
figure('Name','Simulink - trajetoria');
plot(R(:,1), R(:,4), 'k--', X(:,1), X(:,2), 'b'); axis equal; grid on;
legend('referencia','robo'); title('Modelo Simulink gerado (controlador melhorado)');
figure('Name','Simulink - torque');
plot(t, tau); grid on; xlabel('t [s]'); ylabel('\tau [N m]'); legend('\tau_l','\tau_r');
fprintf('[Simulink] |tau|max = %.2f\n', max(vecnorm(tau,2,2)));
end