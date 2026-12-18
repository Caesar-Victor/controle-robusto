function varargout = melhorias_lpv_sys(mode, varargin)
switch mode
    case 'params'
        varargout{1} = params();
    case 'Jac'
        varargout{1} = Jac(varargin{:});
    case 'AmatX'
        varargout{1} = AmatX(varargin{1});
    case 'AmatB'
        varargout{1} = AmatB(varargin{1});
    case 'Bbody'
        varargout{1} = Bbody(varargin{1});
    case 'sched_new'
        varargout{1} = sched_new(varargin{1}, varargin{2});
    case 'sched_paper'
        varargout{1} = sched_paper(varargin{1}, varargin{2});
    case 'plant'
        varargout{1} = plant_fcn(varargin{1});
    case 'ref'
        varargout{1} = ref_fcn(varargin{1});
    case 'ctrl'
        varargout{1} = ctrl_core(varargin{1}, varargin{2}, varargin{3});
    case 'local_hinf'
        varargout{1} = local_hinf(varargin{:});
    otherwise
        error('Modo invalido.');
end
end

% ===== abaixo ficam as funcoes que voce ja tem hoje =====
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

function A = AmatX(w)
R90 = [0 -1; 1 0];
A = [-eye(2), eye(2); -w*R90 - eye(2), w*R90 + eye(2)];
end

function A = AmatB(w)
R90 = [0 -1; 1 0];
N = w*R90;
A = [-(N+eye(2)), eye(2); -(N+eye(2)), eye(2)];
end

function B = Bbody(P)
B = [zeros(2); Jac(P,1,0)/P.M1];
end

function K = sched_new(G, om)
ws = G.ws(:).';
if numel(ws) == 1
    K = G.K(:,:,1);
    return;
end

if om <= ws(1)
    K = G.K(:,:,1);
    return;
end

if om >= ws(end)
    K = G.K(:,:,end);
    return;
end

idx = find(om >= ws, 1, 'last');
if idx == numel(ws)
    idx = numel(ws) - 1;
end

w1 = ws(idx);
w2 = ws(idx + 1);
lam = (om - w1) / (w2 - w1);
K = (1 - lam) * G.K(:,:,idx) + lam * G.K(:,:,idx + 1);
end


function K = sched_paper(Pp, th)
th = mod(th, 2*pi);
r1 = (2*pi - th)/(2*pi); r2 = 1 - r1;
K = r1*Pp.K1 + r2*Pp.K2;
end

function dx = plant_fcn(u)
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

function y = ref_fcn(t)
y = [cos(t); -sin(t); -cos(t); sin(t); cos(t); -sin(t)];
end

function tau = ctrl_core(x, ref, sel)
persistent S
if isempty(S)
    baseDir = fileparts(mfilename('fullpath'));
    a = load(fullfile(baseDir, 'melhorias_gains.mat'));
    b = load(fullfile(baseDir, 'melhorias_gains_paper.mat'));
    S.new = a.G;
    S.paper = b.Pp;
end

P = params();
th = x(5);
c = cos(th);
s = sin(th);
dq = x(3:4);
om = (-dq(1) * s + dq(2) * c) / P.d;

x1 = [ref(1) - x(1); ref(4) - x(2)];
de = [ref(2) - x(3); ref(5) - x(4)];

if strcmp(sel, 'new')
    alpha = S.new.alpha;
    Rt = [c s; -s c];
    x2 = de + alpha * x1;
    z = [Rt * x1; Rt * x2];
    uc = -sched_new(S.new, om) * z;
else
    x2 = de + x1;
    uc = -sched_paper(S.paper, th) * [x1; x2];
end

J = Jac(P, c, s);
M2 = P.M1 / J;
V2 = -M2 * om * [0 -1; 1 0];
tau = uc + M2 * [ref(3); ref(6)] + V2 * [ref(2); ref(5)];
end

function C = local_hinf(Nv, Tij, g, eps_)
C = [];
n = size(Tij(1, 1, g), 1);

for i = 1:Nv
    C = [C, Tij(i,i,g) <= -eps_*eye(n)]; %#ok<AGROW>
    for j = i+1:Nv
        C = [C, Tij(i,j,g) + Tij(j,i,g) <= -eps_*eye(n)]; %#ok<AGROW>
    end
end
end
