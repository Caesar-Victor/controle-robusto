function rd = animacao_ponte(t, x, u, h, par, anim)
%ANIMACAO_PONTE Ponte entre o Simulink e a animação HTML (uihtml)
%   rd = animacao_ponte(t, x, u, h, par, anim) é chamada (extrinsic) pelo
%   bloco Ponte_Animacao a cada Tanim segundos. Ela
%     - abre a janela com pendulo_animacao.html na primeira chamada;
%     - envia à animação o estado x, a força u, o distúrbio e as
%       pertinências h;
%     - devolve rd = [ref; d], em que ref é a posição do mouse sobre o
%       trilho [m] e d é o pulso de força [N] gerado por um clique.
%   anim = [refMax Tpulso].

persistent fig hc tAnt pulso

refMax = anim(1);
Tpulso = anim(2);
novaSimulacao = isempty(tAnt) || t <= tAnt;
tAnt = t;

if novaSimulacao
    setappdata(groot, 'PenduloPDC_fechada', false);
    pulso = [0 -Inf];
end
if getappdata0(groot, 'PenduloPDC_fechada', false)
    rd = [0; 0];                % janela fechada pelo usuário: não reabre
    return
end

if isempty(fig) || ~isvalid(fig)
    [fig, hc] = abrirJanela();
end

cfg = struct('l', par(4), 'thMax', par(7), 'wMax', par(8), ...
             'refMax', refMax, 'Tpulso', Tpulso);
if novaSimulacao
    setappdata(fig, 'config', cfg);
    setappdata(fig, 'ref', 0);
    setappdata(fig, 'cliques', []);
    esperarPagina(fig, 10);
    sendEventToHTMLSource(hc, 'config', cfg);
end

drawnow limitrate               % processa os eventos vindos do HTML

ref = getappdata(fig, 'ref');
ref = min(max(ref, -refMax), refMax);

fila = getappdata(fig, 'cliques');
if ~isempty(fila)
    pulso = [fila(end), t + Tpulso];
    setappdata(fig, 'cliques', []);
end
if t < pulso(2)
    d = pulso(1);
else
    d = 0;
end

sendEventToHTMLSource(hc, 'estado', struct( ...
    't', t, 'x', x(:).', 'u', u, 'd', d, 'ref', ref, 'h', h(:).'));

rd = [ref; d];
end

% -------------------------------------------------------------------------
function [fig, hc] = abrirJanela()
pasta = fileparts(mfilename('fullpath'));
fig = uifigure('Name', 'Pêndulo invertido — controle PDC', ...
               'Position', [80 80 1180 680]);
gl  = uigridlayout(fig, [1 1], 'Padding', 0);
hc  = uihtml(gl, 'HTMLSource', fullfile(pasta, 'pendulo_animacao.html'));
setappdata(fig, 'pronto', false);
setappdata(fig, 'ref', 0);
setappdata(fig, 'cliques', []);
hc.HTMLEventReceivedFcn = @(src, evt) receberEvento(fig, src, evt);
fig.CloseRequestFcn     = @(src, ~) fecharJanela(src);
end

function esperarPagina(fig, tMax)
t0 = tic;
while ~getappdata(fig, 'pronto') && toc(t0) < tMax
    pause(0.05);                % pause também processa eventos
end
end

function receberEvento(fig, hc, evt)
dados = evt.HTMLEventData;
switch evt.HTMLEventName
    case 'pronto'
        setappdata(fig, 'pronto', true);
        cfg = getappdata0(fig, 'config', []);
        if ~isempty(cfg)
            sendEventToHTMLSource(hc, 'config', cfg);
        end
    case 'mouse'
        setappdata(fig, 'ref', double(dados.ref));
    case 'clique'
        setappdata(fig, 'cliques', [getappdata(fig, 'cliques') double(dados.forca)]);
    case 'pausa'
        mdl = modeloAtivo();
        if isempty(mdl), return, end
        if strcmp(get_param(mdl, 'SimulationStatus'), 'paused')
            set_param(mdl, 'SimulationCommand', 'continue');
            sendEventToHTMLSource(hc, 'status', struct('pausado', false));
        else
            set_param(mdl, 'SimulationCommand', 'pause');
            sendEventToHTMLSource(hc, 'status', struct('pausado', true));
        end
end
end

function fecharJanela(fig)
setappdata(groot, 'PenduloPDC_fechada', true);
mdl = modeloAtivo();
if ~isempty(mdl)
    set_param(mdl, 'SimulationCommand', 'stop');
end
delete(fig);
end

function mdl = modeloAtivo()
% modelo carregado que está em simulação (rodando ou pausado)
mdl = '';
bds = find_system('SearchDepth', 0, 'type', 'block_diagram');
for k = 1:numel(bds)
    if any(strcmp(get_param(bds{k}, 'SimulationStatus'), {'running', 'paused'}))
        mdl = bds{k};
        return
    end
end
end

function v = getappdata0(obj, nome, padrao)
if isappdata(obj, nome)
    v = getappdata(obj, nome);
else
    v = padrao;
end
end
