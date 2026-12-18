function melhorias_lpv_run()
% MELHORIAS_LPV_RUN  Fluxo principal do experimento.

clc;
close all;

opt.alpha      = 2;
opt.omegaRange = [0.5 1.5];
opt.ws         = [0.5 0.8 1.5];   % ponto assimétrico no politopo
opt.eta        = 1e-1;
opt.xMax       = 1e2;
opt.gammaSlack = 0.25;
opt.solver     = 'sedumi';
opt.x0         = [2; 2; 0; 0; 0];
opt.tf         = 10;


baseDir = fileparts(mfilename('fullpath'));
figDir = fullfile(baseDir, 'figures');
if ~exist(figDir, 'dir')
    mkdir(figDir);
end

G = melhorias_lpv_synth(opt);
save(fullfile(baseDir, 'melhorias_gains.mat'), 'G');

Pp = paperGains();
save(fullfile(baseDir, 'melhorias_gains_paper.mat'), 'Pp');

melhorias_lpv_verify(G, Pp, opt, figDir);
melhorias_lpv_compare_sim(G, Pp, opt, figDir);
melhorias_lpv_build_simulink(opt);
melhorias_lpv_run_simulink(opt);
end

function Pp = paperGains()
Pp.K1 = [-13.8323 10.4882 -2.6317 2.1816; -2.5738 -21.7760 -0.7221 -4.0838];
Pp.K2 = [-611.7131 604.7814 -160.4825 209.8870; -439.3098 -705.9272 -156.5334 -217.6792];
end

function G = melhorias_lpv_synth(opt) %#ok<DEFNU>
P = melhorias_lpv_sys('params');

%ws = unique(opt.omegaRange(:).');
if isfield(opt, 'ws') && ~isempty(opt.ws)
    ws = unique(opt.ws(:).');
else
    ws = unique(opt.omegaRange(:).');
end

Nv = numel(ws);

Av = cell(1, Nv);
Bv = cell(1, Nv);
for i = 1:Nv
    Av{i} = melhorias_lpv_sys('AmatB', ws(i));
    Bv{i} = melhorias_lpv_sys('Bbody', P);
end

Bw = [zeros(2); eye(2)];
Cz = [eye(2) zeros(2)];
He = @(M) M + M';
eps_ = 1e-5;

X = sdpvar(4, 4, 'symmetric');
H = cell(1, Nv);
for j = 1:Nv
    H{j} = sdpvar(2, 4, 'full');
end
gam = sdpvar(1);
t = sdpvar(1);

Pij = @(i,j) He(Av{i}*X + Bv{i}*H{j}) + 2*opt.alpha*X;
Tij = @(i,j,g) [He(Av{i}*X + Bv{i}*H{j}), Bw, X*Cz'; ...
                Bw', -g*eye(2), zeros(2); ...
                Cz*X, zeros(2), -g*eye(2)];

base = [X >= opt.eta*eye(4), X <= opt.xMax*eye(4)];
for i = 1:Nv
    base = [base, Pij(i,i) <= -eps_*eye(4)]; %#ok<AGROW>
    for j = i+1:Nv
        base = [base, Pij(i,j) + Pij(j,i) <= -eps_*eye(4)]; %#ok<AGROW>
    end
end

ops = sdpsettings('solver','sedumi','verbose',0,'removeequalities',1);
ops.sedumi.eps = 1e-10;
ops.sedumi.maxiter = 300;

s1 = optimize([base, melhorias_lpv_sys('local_hinf', Nv, Tij, gam, eps_)], gam, ops);
if s1.problem ~= 0
    error('Estágio 1 falhou: %s', yalmiperror(s1.problem));
end
gStar = value(gam);
fprintf('gamma minimo (estagio 1) = %.4f\n', gStar);

gMax = (1 + opt.gammaSlack) * gStar;
Cg = [];
for j = 1:Nv
    Cg = [Cg, [t*eye(2), H{j}; H{j}', eye(4)] >= 0]; %#ok<AGROW>
end

s2 = optimize([base, melhorias_lpv_sys('local_hinf', Nv, Tij, gMax, eps_), Cg], t, ops);
if s2.problem ~= 0
    error('Estágio 2 falhou: %s', yalmiperror(s2.problem));
end

Xv = value(X);
G.K = zeros(2, 4, Nv);
for j = 1:Nv
    G.K(:,:,j) = value(H{j}) / Xv;
end
G.ws = ws;
G.gamma = gMax;
G.gammaStar = gStar;
G.alpha = opt.alpha;

for j = 1:Nv
    fprintf('||K(w=%.2f)|| = %.3f\n', ws(j), norm(G.K(:,:,j)));
end
end

function melhorias_lpv_verify(G, Pp, opt, figDir)
P = melhorias_lpv_sys('params');

wRange = [-3 3];   % mesma faixa para ambos
wg = linspace(wRange(1), wRange(2), 25);
Bb = melhorias_lpv_sys('Bbody', P);

wsPlot = linspace(wRange(1), wRange(2), 200).';
newRe = zeros(size(wsPlot));
newK = zeros(size(wsPlot));


for k = 1:numel(wsPlot)
    w = wsPlot(k);
    K = melhorias_lpv_sys('sched_new', G, w);
    newRe(k) = max(real(eig(melhorias_lpv_sys('AmatB', w) + Bb * K)));
    newK(k) = norm(K);
end

thg = linspace(0, 2*pi, 361).';
paperRe = zeros(size(thg));
paperK = zeros(size(thg));
maxH = 0;

for k = 1:numel(thg)
    th = thg(k);
    Bt = [zeros(2); melhorias_lpv_sys('Jac', P, cos(th), sin(th)) / P.M1];
    K = melhorias_lpv_sys('sched_paper', Pp, th);

    paperK(k) = norm(K);

    maxReTh = -inf;
    for w = wg
        maxReTh = max(maxReTh, max(real(eig(melhorias_lpv_sys('AmatX', w) + Bt * K))));
    end
    paperRe(k) = maxReTh;

    try
        sys = ss(melhorias_lpv_sys('AmatX', 1) + Bt * K, [zeros(2); eye(2)], [eye(2) zeros(2)], 0);
        maxH = max(maxH, norm(sys, inf));
    catch
    end
end

fprintf('\n=== Verificação ===\n');
fprintf('novo  : max Re(eig) (w em [-3,3]) = %.3f | max||K|| = %.2f\n', max(newRe), max(newK));
fprintf('artigo: max Re(eig) (theta,w)       = %.3f | max||K|| = %.2f | max||Twz||inf = %.4f\n', ...
    max(paperRe), max(paperK), maxH);
fprintf('Meta: Re < -%.1f ; gamma garantido (novo) = %.4f ; gamma artigo = 0.2039\n', opt.alpha, G.gamma);
fprintf('Salto de K em theta=2*pi: novo = 0 ; artigo = %.2e\n', norm(Pp.K1 - Pp.K2));

fig = figure('Name', 'Verificacao de ganhos');
clf(fig);

subplot(2,2,1);
plot(wsPlot, newRe, 'LineWidth', 1.2);
grid on;
xlabel('\omega');
ylabel('max Re(eig)');
title('Novo: estabilidade');

subplot(2,2,2);
plot(wsPlot, newK, 'LineWidth', 1.2);
grid on;
xlabel('\omega');
ylabel('||K||');
title('Novo: norma do ganho');

subplot(2,2,3);
plot(thg, paperRe, 'LineWidth', 1.2);
grid on;
xlabel('\theta');
ylabel('max Re(eig)');
title('Artigo: estabilidade');

subplot(2,2,4);
plot(thg, paperK, 'LineWidth', 1.2);
grid on;
xlabel('\theta');
ylabel('||K||');
title('Artigo: norma do ganho');

saveFigure(fig, 'verificacao_ganhos', figDir);
end

function melhorias_lpv_compare_sim(G, Pp, opt, figDir)
sels = {'new', 'paper'};
colors = lines(2);
P = melhorias_lpv_sys('params');

simData = struct('sel', {}, 't', {}, 'X', {}, 'tau', {}, 'err', {}, ...
                 'condJ', {}, 'tauFbNorm', {}, 'tauFfNorm', {});

for i = 1:2
    sel = sels{i};

    f = @(t, x) melhorias_lpv_sys('plant', ...
        [x; melhorias_lpv_sys('ctrl', x, melhorias_lpv_sys('ref', t), sel)]);
    sol = ode15s(f, [0 opt.tf], opt.x0);

    t = linspace(0, opt.tf, 2000).';
    X = deval(sol, t).';

    tau = zeros(numel(t), 2);
    err = zeros(numel(t), 1);
    condJ = zeros(numel(t), 1);
    tauFbNorm = zeros(numel(t), 1);
    tauFfNorm = zeros(numel(t), 1);

    for k = 1:numel(t)
        xk = X(k, :).';
        ref = melhorias_lpv_sys('ref', t(k));

        c = cos(xk(5));
        s = sin(xk(5));
        J = melhorias_lpv_sys('Jac', P, c, s);
        om = (-xk(3) * s + xk(4) * c) / P.d;

        x1 = [ref(1) - xk(1); ref(4) - xk(2)];
        de = [ref(2) - xk(3); ref(5) - xk(4)];
        x2 = de + x1;

        if strcmp(sel, 'new')
            Rt = [c s; -s c];
            z = [Rt * x1; Rt * (de + G.alpha * x1)];
            K = melhorias_lpv_sys('sched_new', G, om);
            tauFb = -K * z;
        else
            K = melhorias_lpv_sys('sched_paper', Pp, xk(5));
            tauFb = -K * [x1; de + x1];
        end

        M2 = P.M1 / J;
        V2 = -M2 * om * [0 -1; 1 0];
        tauFf = M2 * [ref(3); ref(6)] + V2 * [ref(2); ref(5)];

        tau(k, :) = (tauFb + tauFf).';
        err(k) = norm([ref(1) - xk(1); ref(4) - xk(2); ref(2) - xk(3); ref(5) - xk(4)]);
        idx = t > 3;
        simData(i).errRms = rms(err(idx));
        condJ(k) = cond(J);
        tauFbNorm(k) = norm(tauFb);
        tauFfNorm(k) = norm(tauFf);
    end

    simData(i).sel = sel;
    simData(i).t = t;
    simData(i).X = X;
    simData(i).tau = tau;
    simData(i).err = err;
    simData(i).condJ = condJ;
    simData(i).tauFbNorm = tauFbNorm;
    simData(i).tauFfNorm = tauFfNorm;
end

fig1 = figure('Name', 'Trajetoria');
clf(fig1);
hold on;
grid on;
axis equal;
th = linspace(0, 2*pi, 400);
plot(cos(th), sin(th), 'k--', 'LineWidth', 1.1, 'DisplayName', 'referência');
for i = 1:2
    plot(simData(i).X(:,1), simData(i).X(:,2), 'LineWidth', 1.2, ...
        'Color', colors(i,:), 'DisplayName', simData(i).sel);
end
xlabel('x');
ylabel('y');
title('Trajetória no plano');
legend('Location', 'best');
saveFigure(fig1, 'trajetoria_plano', figDir);

fig2 = figure('Name', 'Erro e torque');
clf(fig2);

subplot(2,1,1);
hold on;
grid on;
for i = 1:2
    plot(simData(i).t, simData(i).err, 'LineWidth', 1.2, ...
        'Color', colors(i,:), 'DisplayName', simData(i).sel);
end
xlabel('t [s]');
ylabel('||erro||');
title('Erro de rastreamento');
legend('Location', 'best');

subplot(2,1,2);
hold on;
grid on;
for i = 1:2
    plot(simData(i).t, vecnorm(simData(i).tau, 2, 2), 'LineWidth', 1.2, ...
        'Color', colors(i,:), 'DisplayName', simData(i).sel);
end
xlabel('t [s]');
ylabel('||\tau||');
title('Norma do torque');
legend('Location', 'best');
saveFigure(fig2, 'erro_torque', figDir);

fig3 = figure('Name', 'Estados');
clf(fig3);
hold on;
grid on;
for i = 1:2
    plot(simData(i).t, simData(i).X(:,1), 'LineWidth', 1.1, ...
        'Color', colors(i,:), 'DisplayName', [simData(i).sel ' - x']);
    plot(simData(i).t, simData(i).X(:,2), '--', 'LineWidth', 1.1, ...
        'Color', colors(i,:), 'DisplayName', [simData(i).sel ' - y']);
end
xlabel('t [s]');
ylabel('estados');
title('Histórico dos estados');
legend('Location', 'best');
saveFigure(fig3, 'historico_estados', figDir);
end

function saveFigure(fig, baseName, figDir)
if ~exist(figDir, 'dir')
    mkdir(figDir);
end
exportgraphics(fig, fullfile(figDir, [baseName '.png']), 'Resolution', 300);
exportgraphics(fig, fullfile(figDir, [baseName '.pdf']), 'ContentType', 'vector');
end

function melhorias_lpv_run_simulink(opt)
mdl = 'melhorias_lpv_sim';
baseDir = fileparts(mfilename('fullpath'));
slxFile = fullfile(baseDir, [mdl '.slx']);

if ~bdIsLoaded(mdl)
    if isfile(slxFile)
        load_system(slxFile);
    else
        error('Modelo nao encontrado. Rode melhorias_lpv_build_simulink(opt) primeiro.');
    end
end

simIn = Simulink.SimulationInput(mdl);
simIn = simIn.setModelParameter('StopTime', num2str(opt.tf), 'Solver', 'ode15s');
simIn = simIn.setVariable('x0_sim', opt.x0);

so = sim(simIn);

try
    [tX, X] = unpackLoggedSignal(so, 'xlog', opt.tf);
    [tT, tau] = unpackLoggedSignal(so, 'taulog', opt.tf);
    [tR, R] = unpackLoggedSignal(so, 'reflog', opt.tf);

    X = ensureTimeMajor(X, tX);
    tau = ensureTimeMajor(tau, tT);
    R = ensureTimeMajor(R, tR);

    fprintf('\n[Simulink]\n');
    fprintf('  xlog:  %dx%d\n', size(X,1), size(X,2));
    fprintf('  taulog:%dx%d\n', size(tau,1), size(tau,2));
    fprintf('  reflog:%dx%d\n', size(R,1), size(R,2));
    fprintf('  x0 = [%.4f %.4f %.4f %.4f %.4f]\n', X(1,:));
    fprintf('  xf = [%.4f %.4f %.4f %.4f %.4f]\n', X(end,:));
    fprintf('  tau max por canal = [%.3f %.3f]\n', max(abs(tau(:,1))), max(abs(tau(:,2))));
    fprintf('  ||tau||max = %.3f\n', max(vecnorm(tau, 2, 2)));
    idx = tX > 3;

    if size(X,1) == size(R,1)
        err = vecnorm([R(:,1) - X(:,1), ...
            R(:,4) - X(:,2), ...
            R(:,2) - X(:,3), ...
            R(:,5) - X(:,4)], 2, 2);

        fprintf('  RMS do erro para t > 3 s = %.4f\n', rms(err(idx)));
    else
        fprintf('  Nao foi possivel calcular o RMS: sinais com tamanhos diferentes.\n');
    end

catch ME
    fprintf('[Simulink] simulacao concluida, mas nao consegui ler os sinais: %s\n', ME.message);
end
end

function data = ensureTimeMajor(data, t)
data = double(data);
t = double(t(:));

if size(data,1) ~= numel(t) && size(data,2) == numel(t)
    data = data.';
end
end

function melhorias_lpv_build_simulink(opt, forceRebuild)
if nargin < 2 || isempty(forceRebuild)
    forceRebuild = false;
end

mdl = 'melhorias_lpv_sim';
baseDir = fileparts(mfilename('fullpath'));
slxFile = fullfile(baseDir, [mdl '.slx']);

assignin('base', 'x0_sim', opt.x0);

if bdIsLoaded(mdl) && ~forceRebuild
    if ~isfile(slxFile)
        save_system(mdl, slxFile);
    end
    fprintf('[Simulink] usando o modelo ja carregado: %s\n', mdl);
    return;
end

if isfile(slxFile) && ~forceRebuild
    load_system(slxFile);
    fprintf('[Simulink] modelo existente encontrado, nao vou recriar.\n');
    return;
end

if forceRebuild && isfile(slxFile)
    delete(slxFile);
end

new_system(mdl);
open_system(mdl);

add_block('simulink/Sources/Clock', [mdl '/Clock'], ...
    'Position', [20 40 50 60]);

add_block('simulink/Continuous/Integrator', [mdl '/Int'], ...
    'InitialCondition', 'x0_sim', ...
    'Position', [560 120 600 160]);

add_block('simulink/Signal Routing/Mux', [mdl '/MuxC'], ...
    'Inputs', '2', 'Position', [270 90 275 140]);

add_block('simulink/Signal Routing/Mux', [mdl '/MuxP'], ...
    'Inputs', '2', 'Position', [470 200 475 260]);

add_block('simulink/Signal Routing/Demux', [mdl '/DemuxX'], ...
    'Outputs', '5', 'Position', [620 90 625 210]);

add_block('simulink/Signal Routing/Demux', [mdl '/DemuxRef'], ...
    'Outputs', '6', 'Position', [260 20 265 150]);

add_block('simulink/Sinks/XY Graph', [mdl '/XY Reference'], ...
    'Position', [670 20 840 140]);

add_block('simulink/Sinks/XY Graph', [mdl '/XY Trajectory'], ...
    'Position', [670 160 840 280]);

add_block('simulink/Sinks/Scope', [mdl '/State Scope'], ...
    'Position', [670 300 840 400]);

add_block('simulink/Sinks/Scope', [mdl '/Torque Scope'], ...
    'Position', [670 430 840 530]);

add_interp(mdl, 'Ref',   'melhorias_lpv(''ref'',u)',   '6', [90 30 230 70]);
add_interp(mdl, 'Ctrl',  'melhorias_lpv(''ctrl'',u)',  '2', [310 90 430 140]);
add_interp(mdl, 'Plant', 'melhorias_lpv(''plant'',u)', '5', [510 210 630 260]);

vars = {'xlog', 'taulog', 'reflog'};
for k = 1:3
    add_block('simulink/Sinks/To Workspace', [mdl '/' vars{k}], ...
        'VariableName', vars{k}, ...
        'SaveFormat', 'Timeseries', ...
        'Position', [700 40 + 60*k 780 70 + 60*k]);
end

add_line(mdl, 'Clock/1', 'Ref/1');

add_line(mdl, 'Int/1', 'MuxC/1');
add_line(mdl, 'Ref/1', 'MuxC/2');
add_line(mdl, 'MuxC/1', 'Ctrl/1');

add_line(mdl, 'Int/1', 'MuxP/1');
add_line(mdl, 'Ctrl/1', 'MuxP/2');
add_line(mdl, 'MuxP/1', 'Plant/1');
add_line(mdl, 'Plant/1', 'Int/1');

add_line(mdl, 'Int/1', 'xlog/1');
add_line(mdl, 'Ctrl/1', 'taulog/1');
add_line(mdl, 'Ref/1', 'reflog/1');

add_line(mdl, 'Ref/1', 'DemuxRef/1');
add_line(mdl, 'DemuxRef/1', 'XY Reference/1');
add_line(mdl, 'DemuxRef/4', 'XY Reference/2');

add_line(mdl, 'Int/1', 'DemuxX/1');
add_line(mdl, 'DemuxX/1', 'XY Trajectory/1');
add_line(mdl, 'DemuxX/2', 'XY Trajectory/2');

add_line(mdl, 'Int/1', 'State Scope/1');
add_line(mdl, 'Ctrl/1', 'Torque Scope/1');

set_param(mdl, 'StopTime', num2str(opt.tf), 'Solver', 'ode15s');
save_system(mdl, slxFile);
close_system(mdl, 0);
end

function [t, data] = unpackLoggedSignal(so, name, tf)
sig = so.(name);

if isa(sig, 'timeseries')
    t = sig.Time(:);
    data = sig.Data;
elseif isstruct(sig) && isfield(sig, 'Time') && isfield(sig, 'Data')
    t = sig.Time(:);
    data = sig.Data;
elseif isnumeric(sig)
    data = sig;

    if isprop(so, 'tout') && ~isempty(so.tout)
        t = so.tout(:);
        if size(data,1) ~= numel(t) && size(data,2) == numel(t)
            data = data.';
        end
    else
        t = linspace(0, tf, size(data,1)).';
    end
else
    error('Formato nao suportado para o sinal %s.', name);
end

data = double(data);
t = double(t);

if size(data,1) ~= numel(t) && size(data,2) == numel(t)
    data = data.';
end
end

function add_interp(mdl, name, expr, outdim, pos)
cands = {'simulink/User-Defined Functions/Interpreted MATLAB Fcn', ...
    'simulink/User-Defined Functions/Interpreted MATLAB Function'};
try
    f = find_system('simulink','SearchDepth',3,'RegExp','on','Name','Interpreted MATLAB');
    cands = [cands, f(:)'];
catch
end
for k = 1:numel(cands)
    try
        add_block(cands{k}, [mdl '/' name], 'MATLABFcn', expr, ...
            'OutputDimensions', outdim, 'Position', pos);
        return
    catch
    end
end
error(['Nao achei o bloco Interpreted MATLAB Function. ' ...
    'Procure-o na biblioteca (User-Defined Functions) e me diga o nome exato.']);
end