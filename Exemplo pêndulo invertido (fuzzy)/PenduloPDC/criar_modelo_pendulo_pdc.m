function criar_modelo_pendulo_pdc(mdl)
%CRIAR_MODELO_PENDULO_PDC Constrói o diagrama Simulink do exemplo PDC
%   criar_modelo_pendulo_pdc(mdl) cria e salva mdl.slx (padrão:
%   'pendulo_pdc') na pasta deste arquivo. Os parâmetros (par, etaLim, x0,
%   Tpasso, Ts_ctrl, Tanim, Umax, tauRef, anim) são lidos do workspace base
%   (pendulo_parametros.m e pendulo_ts.m) e os ganhos da célula K.
%
%   Diagrama:
%     Ponte_Animacao  --ref-->  Prefiltro --> Controlador_PDC --> Saturacao
%          |  (d)                                  ^                  |
%          +------------------------------> Soma <-+------------------+
%                                             |    |
%                                             v    | x
%                                           Planta-+

if nargin < 1, mdl = 'pendulo_pdc'; end
pasta = fileparts(mfilename('fullpath'));

if bdIsLoaded(mdl)
    close_system(mdl, 0);
end
new_system(mdl);

MF = 'simulink/User-Defined Functions/MATLAB Function';

%% Blocos principais
add_block('simulink/Sources/Clock', [mdl '/Relogio'], ...
    'Position', [40 52 70 78]);

add_block(MF, [mdl '/Ponte_Animacao'], 'Position', [130 30 300 170]);
configurarMF([mdl '/Ponte_Animacao'], strjoin({
    'function rd = ponte_animacao(t, x, u, h, par, anim)'
    '% Comunicação com a animação HTML (executa a cada Tanim segundos).'
    '% Saída: rd = [ref; d] -> referência do mouse [m] e distúrbio [N].'
    'coder.extrinsic(''animacao_ponte'');'
    'rd = zeros(2,1);'
    'rd = animacao_ponte(t, x, u, h, par, anim);'
    'end'}, newline), {'par', 'anim'}, 'Tanim');

add_block('simulink/Signal Routing/Demux', [mdl '/DemuxRD'], ...
    'Outputs', '2', 'Position', [345 40 350 160]);

add_block('simulink/Continuous/Transfer Fcn', [mdl '/Prefiltro'], ...
    'Numerator', '1', 'Denominator', '[tauRef 1]', ...
    'Position', [400 45 480 85]);

add_block(MF, [mdl '/Controlador_PDC'], 'Position', [560 200 730 300]);
configurarMF([mdl '/Controlador_PDC'], strjoin({
    'function [u, h] = controlador_pdc(x, xref, par, etaLim)'
    '% Lei de controle PDC:  u = sum_i h_i(x) K{i} (x - [xref; 0; 0; 0])'
    '% Os ganhos K{i} são lidos da variável celular K do workspace base a'
    '% cada amostra (pdc_ganhos.m), e podem ser trocados durante a simulação.'
    'coder.extrinsic(''pdc_ganhos'');'
    'h = ts_pertinencias(x, par, etaLim);   % pertinências (16x1)'
    'Kmat = zeros(16, 4);'
    'Kmat = pdc_ganhos();                   % linha i = K{i}'
    'e = x - [xref; 0; 0; 0];'
    'u = 0;'
    'for i = 1:16'
    '    u = u + h(i)*(Kmat(i,:)*e);'
    'end'
    'end'}, newline), {'par', 'etaLim'}, 'Ts_ctrl');

add_block('simulink/Discontinuities/Saturation', [mdl '/Saturacao'], ...
    'UpperLimit', 'Umax', 'LowerLimit', '-Umax', ...
    'Position', [790 215 830 255]);

add_block('simulink/Math Operations/Sum', [mdl '/Soma'], ...
    'Inputs', '++', 'IconShape', 'rectangular', ...
    'Position', [890 212 920 268]);

%% Planta não linear (subsistema)
sub = [mdl '/Planta'];
add_block('built-in/Subsystem', sub, 'Position', [970 210 1080 270]);
add_block('simulink/Sources/In1', [sub '/F'], 'Position', [40 103 70 117]);
add_block(MF, [sub '/Dinamica'], 'Position', [140 50 300 130]);
configurarMF([sub '/Dinamica'], strjoin({
    'function dx = dinamica(x, F, par)'
    '% Modelo não linear do pêndulo invertido sobre carrinho'
    'dx = pendulo_dinamica(x, F, par);'
    'end'}, newline), {'par'}, '');
add_block('simulink/Continuous/Integrator', [sub '/Integrador'], ...
    'InitialCondition', 'x0', 'Position', [360 72 400 108]);
add_block('simulink/Sinks/Out1', [sub '/x'], 'Position', [470 83 500 97]);
add_line(sub, 'F/1', 'Dinamica/2', 'autorouting', 'smart');
add_line(sub, 'Dinamica/1', 'Integrador/1', 'autorouting', 'smart');
add_line(sub, 'Integrador/1', 'x/1', 'autorouting', 'smart');
add_line(sub, 'Integrador/1', 'Dinamica/1', 'autorouting', 'smart');

%% Visualização e registro
add_block('simulink/Signal Routing/Demux', [mdl '/DemuxX'], ...
    'Outputs', '4', 'Position', [1140 340 1145 460]);
add_block('simulink/Signal Routing/Mux', [mdl '/MuxPos'], ...
    'Inputs', '2', 'Position', [1210 335 1215 375]);
add_block('simulink/Signal Routing/Mux', [mdl '/MuxU'], ...
    'Inputs', '2', 'Position', [1210 470 1215 510]);
add_block('simulink/Sinks/Scope', [mdl '/Escopo'], ...
    'NumInputPorts', '3', 'Position', [1280 370 1320 470]);
add_block('simulink/Signal Routing/Mux', [mdl '/MuxDados'], ...
    'Inputs', '[1 4 1 1]', 'Position', [1210 550 1215 640]);
add_block('simulink/Sinks/To Workspace', [mdl '/Dados'], ...
    'VariableName', 'dados', 'SaveFormat', 'Structure With Time', ...
    'SampleTime', 'Tanim', 'MaxDataPoints', 'inf', ...
    'Position', [1270 580 1350 610]);

%% Ligações
ln = @(a, b) add_line(mdl, a, b, 'autorouting', 'smart');
ln('Relogio/1', 'Ponte_Animacao/1');
ln('Ponte_Animacao/1', 'DemuxRD/1');
nomear(ln('DemuxRD/1', 'Prefiltro/1'), 'ref');
nomear(ln('DemuxRD/2', 'Soma/2'), 'd');
nomear(ln('Prefiltro/1', 'Controlador_PDC/2'), 'xref');
ln('Controlador_PDC/1', 'Saturacao/1');
nomear(ln('Controlador_PDC/2', 'Ponte_Animacao/4'), 'h');
nomear(ln('Saturacao/1', 'Soma/1'), 'u');
ln('Saturacao/1', 'Ponte_Animacao/3');
nomear(ln('Soma/1', 'Planta/1'), 'F');
nomear(ln('Planta/1', 'Controlador_PDC/1'), 'x');
ln('Planta/1', 'Ponte_Animacao/2');
ln('Planta/1', 'DemuxX/1');

ln('Prefiltro/1', 'MuxPos/1');
ln('DemuxX/1', 'MuxPos/2');
ln('MuxPos/1', 'Escopo/1');
ln('DemuxX/3', 'Escopo/2');
ln('Saturacao/1', 'MuxU/1');
ln('DemuxRD/2', 'MuxU/2');
ln('MuxU/1', 'Escopo/3');

ln('Prefiltro/1', 'MuxDados/1');
ln('Planta/1', 'MuxDados/2');
ln('Saturacao/1', 'MuxDados/3');
ln('DemuxRD/2', 'MuxDados/4');
ln('MuxDados/1', 'Dados/1');

for p = {'DemuxX/2', 'DemuxX/4'}
    add_block('simulink/Sinks/Terminator', [mdl '/Term' p{1}(end)], ...
        'Position', [1180 0 1195 15] + [0 1 0 1]*(345 + 30*str2double(p{1}(end))));
    ln(p{1}, ['Term' p{1}(end) '/1']);
end

%% Configuração da simulação
set_param(mdl, 'SolverType', 'Fixed-step', 'Solver', 'ode4', ...
    'FixedStep', 'Tpasso', 'StopTime', 'inf', ...
    'ReturnWorkspaceOutputs', 'off');
tentar(@() set_param(mdl, 'EnableMultiTasking', 'off'));
tentar(@() set_param(mdl, 'AutoInsertRateTranBlk', 'on'));
% execução em tempo real (Simulation Pacing)
if ~tentar(@() set_param(mdl, 'EnablePacing', 'on', 'PacingRate', 1)) && ...
   ~tentar(@() set_param(mdl, 'EnablePacing', 'on', 'PacingRate', '1'))
    warning('Não foi possível ativar o Simulation Pacing; ative em Run > Simulation Pacing.');
end

%% Nota
tentar(@() criarNota(mdl, [40 330 700 470]));

save_system(mdl, fullfile(pasta, [mdl '.slx']));
open_system(mdl);
fprintf('Modelo %s.slx criado em %s\n', mdl, pasta);
end

% -------------------------------------------------------------------------
function configurarMF(blk, codigo, params, Ts)
% Define o código de um bloco MATLAB Function, os argumentos que são
% parâmetros (lidos do workspace) e, se Ts não for vazio, a amostragem.
ch = find(sfroot, '-isa', 'Stateflow.EMChart', 'Path', blk);
ch.Script = codigo;
for k = 1:numel(params)
    d = find(ch, '-isa', 'Stateflow.Data', 'Name', params{k});
    if isempty(d)
        d = Stateflow.Data(ch);
        d.Name = params{k};
    end
    d.Scope = 'Parameter';
end
if ~isempty(Ts)
    ok = tentar(@() definirAmostragemCfg(blk, Ts));
    if ~ok
        ch.ChartUpdate = 'DISCRETE';
        ch.SampleTime  = Ts;
    end
end
end

function definirAmostragemCfg(blk, Ts)
cfg = get_param(blk, 'MATLABFunctionConfiguration');
cfg.UpdateMethod = 'Discrete';
cfg.SampleTime   = Ts;
end

function nomear(h, nome)
set_param(h, 'Name', nome);
end

function ok = tentar(f)
try
    f();
    ok = true;
catch
    ok = false;
end
end

function criarNota(mdl, pos)
txt = sprintf(['Pêndulo invertido — controle PDC (16 regras)\n' ...
    '1) Execute pendulo_parametros e [A,B,etaLim] = pendulo_ts(par).\n' ...
    '2) Projete os ganhos (Teorema 2) e defina K = {K1,...,K16} no workspace.\n' ...
    '3) Rode o modelo: o carrinho segue o mouse; um clique aplica um pulso de força.\n' ...
    'K pode ser alterado no Command Window durante a simulação.']);
a = Simulink.Annotation([mdl '/Nota']);
a.Text = txt;
a.Position = pos;
end
