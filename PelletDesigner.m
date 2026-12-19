function varargout = PelletDesigner(mode)
%PELLETDESIGNER  Size immobilised-enzyme pellets so the enzyme is fully used.
%
%   PelletDesigner           opens the app.
%   PelletDesigner('test')   runs the built-in accuracy checks (no window).
%
%   For every enzyme-substrate system you enter, the app finds the LARGEST
%   spherical pellet (bead) diameter that still meets BOTH design targets:
%     1. effectiveness factor eta >= target: the share of the enzyme's full
%        activity that the pellet actually delivers, and
%     2. substrate concentration at the pellet centre >= target % of the
%        pellet surface value: substrate reaches the centre, so no enzyme
%        is idle. Set this target to 0 to size on eta alone.
%   Bigger beads handle more easily and give lower pressure drop, so the
%   largest bead that meets the targets is the design value.
%
%   Model: steady diffusion with Michaelis-Menten reaction in a sphere,
%       De*(1/r^2)*d/dr(r^2*dS/dr) = Vmax*S/(Km + S)
%   with a external film at the pellet surface (optional):
%       De*dS/dr at r = R  =  kc*(S_bulk - S_surface)
%   and dS/dr = 0 at r = 0. Solved numerically (no zero- or first-order
%   shortcut) by integrating outward from the pellet centre.
%
%   Inputs per system: Vmax per unit PELLET volume (enzyme loading x
%   specific activity; 1 U per mL of pellet = 1 mM/min), Km, the bulk
%   substrate concentration, the substrate's effective diffusivity De
%   inside the pellet, and the external mass-transfer coefficient kc
%   (0 = film resistance ignored, so the surface equals the bulk).
%
%   Assumptions: spherical pellets, uniform enzyme loading, steady state,
%   constant temperature and De and kc, no inhibition.
%
%   Requires MATLAB R2019b or newer. No toolboxes needed.

if nargin < 1
    mode = 'app';
end
switch lower(mode)
    case 'app'
        fig = pd_buildApp();
        if nargout > 0
            varargout{1} = fig;
        end
    case 'test'
        res = pd_selfTest();
        if nargout > 0
            varargout{1} = res;
        end
    otherwise
        error('PelletDesigner:mode', ...
            'Unknown option "%s". Use PelletDesigner or PelletDesigner(''test'').', mode);
end
end


%% ======================= Numerical core (no window) =======================
% Dimensionless form:  u = S/Km,  x = r/L,  L = sqrt(Km*De/Vmax)
%     u'' + (2/x)*u' = u/(1 + u),   u'(0) = 0
%     film at x = X:  u'(X) = Bi*(beta_B - u(X)),   Bi = kc*L/De
%     (Bi -> infinity means no film: u(X) = beta_B)
% Solved for w = ln(u). Each centre value w(0) gives one pellet: integrate
% outward until the film condition holds. That point is the surface, so
% the pellet radius is R = X*L and the surface value is u(X).
% Effectiveness factor (reaction / rate at surface conditions):
%     eta = 3*(1 + u_s)*w'(X)/X

function s = pd_shoot(wc, betaB, Bi)
lnB = log(betaB);
gap = lnB - wc;
if ~(gap > 0)
    error('PelletDesigner:centre', ...
        'Centre concentration must be lower than the bulk concentration.');
end
a = 1/(1 + exp(wc));                    % (reaction rate / u) at the centre
x0 = 1e-3*min(1, sqrt(6*gap/a));        % start just off the centre ...
y0 = [wc + a*x0^2/6; a*x0/3];           % ... on the series solution
xEnd = 20 + 4*(sqrt(6*(1 + betaB)) + gap);
found = false;
for attempt = 1:6
    opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, ...
        'Events', @(x, y) pd_atSurface(x, y, lnB, betaB, Bi));
    [x, y, xe, ye] = ode45(@pd_rhs, [x0 xEnd], y0, opts);
    if ~isempty(xe)
        found = true;
        break
    end
    xEnd = 4*xEnd;
end
if ~found
    error('PelletDesigner:shoot', 'Integration did not reach the pellet surface.');
end
X = xe(end);
us = exp(ye(end, 1));
s.X = X;
s.us = us;
s.wp = ye(end, 2);
s.eta = 3*(1 + us)*ye(end, 2)/X;
inside = x < X;
s.x = [0; x(inside); X];
s.w = [wc; y(inside, 1); ye(end, 1)];
end

function dy = pd_rhs(x, y)
dy = [y(2); 1/(1 + exp(y(1))) - y(2)^2 - 2*y(2)/x];
end

function [value, isterminal, direction] = pd_atSurface(~, y, lnB, betaB, Bi)
if isinf(Bi)
    value = y(1) - lnB;                 % surface held at the bulk value
else
    u = exp(y(1));
    value = u*y(2) - Bi*(betaB - u);    % film balance at the surface
end
isterminal = 1;
direction = 1;
end

function wc = pd_wcForEta(etaTarget, betaB, Bi)
% Centre value giving effectiveness factor etaTarget. eta rises as the
% centre concentration approaches the bulk value (smaller pellet).
lnB = log(betaB);
f = @(w) pd_shoot(w, betaB, Bi).eta - etaTarget;
span = 8;
lo = lnB - span;
while f(lo) > 0
    span = 2*span;
    if span > 3e4
        error('PelletDesigner:target', 'Target effectiveness factor is too low.');
    end
    lo = lnB - span;
end
wc = fzero(f, [lo, lnB - 1e-7], optimset('TolX', 1e-9));
end

function wc = pd_wcForCentre(ratioTarget, betaB, Bi)
% Centre value at which the centre/surface concentration ratio equals
% ratioTarget. The ratio rises towards 1 as the pellet gets smaller.
lnB = log(betaB);
h = @(w) w - log(pd_shoot(w, betaB, Bi).us) - log(ratioTarget);
span = 8;
lo = lnB - span;
while h(lo) > 0
    span = 2*span;
    if span > 3e4
        error('PelletDesigner:centre', 'Centre target cannot be reached.');
    end
    lo = lnB - span;
end
wc = fzero(h, [lo, lnB - 1e-7], optimset('TolX', 1e-9));
end

function wc = pd_wcForX(Xtarget, betaB, Bi)
% Centre value giving dimensionless radius Xtarget (X falls as w rises).
lnB = log(betaB);
f = @(w) pd_shoot(w, betaB, Bi).X - Xtarget;
span = 8;
lo = lnB - span;
while f(lo) < 0
    span = 2*span;
    if span > 3e4
        error('PelletDesigner:size', 'Pellet size is out of range.');
    end
    lo = lnB - span;
end
wc = fzero(f, [lo, lnB - 1e-7], optimset('TolX', 1e-9));
end

function c = pd_etaCurve(betaB, Bi, Xmax)
% Effectiveness factor against dimensionless radius, from 0 up to Xmax.
lnB = log(betaB);
lnqEnd = -4;                                   % lnq = ln(Sc/Sb)
while pd_shoot(lnB + lnqEnd, betaB, Bi).X < Xmax && lnqEnd > -3e4
    lnqEnd = 2*lnqEnd;
end
lnq = [log1p(-logspace(-6, log10(0.5), 25)), ...
       -logspace(log10(log(2)), log10(-lnqEnd), 45)];
n = numel(lnq);
X = zeros(1, n);
eta = zeros(1, n);
for k = 1:n
    s = pd_shoot(lnB + lnq(k), betaB, Bi);
    X(k) = s.X;
    eta(k) = s.eta;
end
[X, order] = sort(X);
c.X = [0, X];
c.eta = [1, eta(order)];
end

function r = pd_design(p, etaTarget, centreTarget)
% p: SI values  Vmax [mol m^-3 s^-1], Km and Sb [mol m^-3],
%               De [m^2 s^-1], kc [m s^-1] (0 = no film resistance)
% etaTarget:    minimum effectiveness factor (0-1)
% centreTarget: minimum centre/surface concentration ratio (0-1; 0 = none)
% Result: the largest pellet that meets both targets.
betaB = p.Sb/p.Km;
L = sqrt(p.Km*p.De/p.Vmax);
if p.kc > 0
    Bi = p.kc*L/p.De;
else
    Bi = Inf;
end
wc = pd_wcForEta(etaTarget, betaB, Bi);
r.limitedBy = 'eta';
if centreTarget > 0
    wcC = pd_wcForCentre(centreTarget, betaB, Bi);
    if wcC > wc                         % higher centre value = smaller pellet
        wc = wcC;
        r.limitedBy = 'centre';
    end
end
s = pd_shoot(wc, betaB, Bi);
r.crit = 'design';
r.etaTarget = etaTarget;
r.centreTarget = centreTarget;
r.betaB = betaB;
r.Bi = Bi;
r.R = s.X*L;
r.D = 2*r.R;
r.eta = s.eta;
r.phi = s.X/3;
r.ratioC = exp(wc);                     % centre / Km
r.ratioS = s.us;                        % surface / Km
r.centreFrac = exp(wc)/s.us;            % centre / surface
r.surfFrac = s.us/betaB;                % surface / bulk
r.Dzero = 2*sqrt(6*p.De*p.Sb/p.Vmax);   % no-film zero-order reference
r.profile = struct('rR', s.x/s.X, 'SS', exp(s.w)/s.us);
s2 = pd_shoot(pd_wcForX(2*s.X, betaB, Bi), betaB, Bi);
r.eta2 = s2.eta;
r.profile2 = struct('rR', s2.x/s2.X, 'SS', exp(s2.w)/s2.us);
Xmax = max(2.5*s.X, 1.15*sqrt(6*betaB));
c = pd_etaCurve(betaB, Bi, Xmax);
r.curve = struct('D', 2*L*c.X, 'eta', c.eta);
r.Dplot = 2*L*Xmax;
% Film check: substrate flux into the pellet should equal the film flux
r.gradFlux = p.De*(p.Km/L)*s.us*s.wp;   % De*dS/dr at the surface
r.filmFlux = p.kc*(p.Sb - s.us*p.Km);   % kc*(S_bulk - S_surface)
end

function ex = pd_examples()
% Illustrative values only - replace them with your own data.
% Columns: name, Vmax (mM/s), Km (mM), S bulk (mM), De (m^2/s), kc (m/s)
ex = {
    'Example A (S >> Km)', 0.10,   2, 100, 6e-10, 0
    'Example B (S ~ Km)',  0.10,  20,  20, 6e-10, 0
    'Example C (S << Km)', 0.10, 100,   2, 6e-10, 0
    'Example D (film)',    0.10,  20,  20, 6e-10, 1e-5
    };
end

function res = pd_selfTest()
fprintf('\nPelletDesigner self-test\n------------------------\n');
pass = true;

% 1. First-order limit (S << Km): eta = 3*(phi*coth(phi) - 1)/phi^2, phi = R*sqrt(k/De)
beta = 1e-6;
err1 = 0;
for lnq = [-0.02 -0.3 -1.5 -5]
    s = pd_shoot(log(beta) + lnq, beta, Inf);
    exact = 3*(s.X*coth(s.X) - 1)/s.X^2;
    err1 = max(err1, abs(s.eta - exact));
end
fprintf('1. First-order limit:  max |eta error|           = %.1e\n', err1);
pass = pass && err1 < 1e-5;

% 2. Zero-order limit (S >> Km): Sc = Ss - Vmax*R^2/(6*De)
beta = 1e7;
err2 = 0;
for q = [0.2 0.5 0.8]
    s = pd_shoot(log(beta*q), beta, Inf);
    exact = sqrt(6*beta*(1 - q));
    err2 = max(err2, abs(s.X - exact)/exact);
end
fprintf('2. Zero-order limit:   max relative radius error = %.1e\n', err2);
pass = pass && err2 < 1e-5;

% 3. Each target is met exactly when it is the one that limits the size
p = struct('Vmax', 0.1, 'Km', 20, 'Sb', 20, 'De', 6e-10, 'kc', 0);
rEta = pd_design(p, 0.95, 0);
rCen = pd_design(p, 0.10, 0.10);
err3 = max(abs(rEta.eta - 0.95), abs(rCen.centreFrac - 0.10));
fprintf('3. Design targets met: max error                 = %.1e\n', err3);
pass = pass && err3 < 1e-6 && strcmp(rEta.limitedBy, 'eta') && strcmp(rCen.limitedBy, 'centre');

% 4. Film: the design still meets its target
pF = p;
pF.kc = 1e-5;
rF = pd_design(pF, 0.95, 0);
rN = pd_design(p, 0.95, 0);
err4 = abs(rF.eta - 0.95);
fprintf('4. Film design meets target: |eta error|         = %.1e\n', err4);
pass = pass && err4 < 1e-6;

% 5. Film: substrate flux into the pellet equals the film flux
err5 = abs(rF.gradFlux - rF.filmFlux)/abs(rF.filmFlux);
fprintf('5. Flux balance at surface: relative mismatch   = %.1e\n', err5);
pass = pass && err5 < 1e-4;

% 6. Film makes the pellet smaller at the same targets
pass6 = rF.D < rN.D;
fprintf('6. Film gives smaller pellet:  %.3f mm (film) < %.3f mm (no film)  %s\n', ...
    1e3*rF.D, 1e3*rN.D, pd_passText(pass6));
pass = pass && pass6;

% 7. Very large film coefficient (Bi ~ 1e3) approaches the no-film answer
pH = p;
pH.kc = 1.7e-3;
rH = pd_design(pH, 0.95, 0);
err7 = abs(rH.D - rN.D)/rN.D;
fprintf('7. Large kc (Bi = %.0f) vs no film: relative D difference = %.1e\n', rH.Bi, err7);
pass = pass && err7 < 1e-2;

% 8. Worked examples with the app's default targets
fprintf('\n8. Examples, targets eta >= 0.95 and centre >= 10 %% of surface:\n');
ex = pd_examples();
examples = struct('name', {}, 'D_mm', {}, 'eta', {}, 'centrePct', {}, ...
    'limitedBy', {}, 'Dzero_mm', {}, 'Bi', {});
for k = 1:size(ex, 1)
    p = struct('Vmax', ex{k, 2}, 'Km', ex{k, 3}, 'Sb', ex{k, 4}, 'De', ex{k, 5}, 'kc', ex{k, 6});
    r = pd_design(p, 0.95, 0.10);
    fprintf('   %-22s D = %6.3f mm  eta = %.3f  Sc/Ss = %5.1f %%  limited by %-6s  Bi = %s\n', ...
        ex{k, 1}, 1e3*r.D, r.eta, 100*r.centreFrac, r.limitedBy, pd_biText(r.Bi));
    examples(k) = struct('name', ex{k, 1}, 'D_mm', 1e3*r.D, 'eta', r.eta, ...
        'centrePct', 100*r.centreFrac, 'limitedBy', r.limitedBy, ...
        'Dzero_mm', 1e3*r.Dzero, 'Bi', r.Bi);
end
if pass
    fprintf('\nAll checks passed.\n\n');
else
    fprintf('\nSOME CHECKS FAILED.\n\n');
end
res = struct('pass', pass, 'firstOrderErr', err1, 'zeroOrderErr', err2, ...
    'targetErr', err3, 'filmErr', err4, 'fluxErr', err5, 'examples', examples);
end

function s = pd_passText(ok)
if ok
    s = 'PASS';
else
    s = 'FAIL';
end
end

function s = pd_biText(Bi)
if isinf(Bi)
    s = 'none';
else
    s = sprintf('%.3g', Bi);
end
end


%% ================================= App ====================================

function fig = pd_buildApp()
C = pd_chars();
fig = uifigure('Name', 'Pellet Size Designer  -  immobilised enzymes', ...
    'Position', [50 50 1200 690]);

main = uigridlayout(fig, [2 1]);
main.RowHeight = {270, '1x'};

% ---------- 1. table of enzyme-substrate systems ----------
top = uipanel(main, 'Title', ...
    '1.  Enzyme-substrate systems   (one row per catalyst + substrate; double-click a cell to edit)');
top.Layout.Row = 1;
top.Layout.Column = 1;
tg = uigridlayout(top, [2 1]);
tg.RowHeight = {'1x', 32};

tbl = uitable(tg, ...
    'ColumnEditable', [true true true true true true false false false false false false], ...
    'ColumnFormat', {'char', 'numeric', 'numeric', 'numeric', 'numeric', 'numeric', ...
                     'char', 'char', 'char', 'char', 'char', 'char'}, ...
    'ColumnWidth', {140, 90, 75, 90, 90, 85, 100, 60, 80, 80, 100, 95}, ...
    'RowName', 'numbered', ...
    'CellEditCallback', @(src, evt) pd_onEdit(fig, evt), ...
    'CellSelectionCallback', @(src, evt) pd_onSelect(fig, evt));
tbl.Layout.Row = 1;
tbl.Layout.Column = 1;

bg = uigridlayout(tg, [1 6]);
bg.Layout.Row = 2;
bg.Layout.Column = 1;
bg.Padding = [0 0 0 0];
bg.ColumnWidth = {'1x', '1x', '1x', '1x', '1x', '1x'};
pd_button(bg, 1, 'Add system', @(src, evt) pd_onAdd(fig));
pd_button(bg, 2, 'Remove selected', @(src, evt) pd_onRemove(fig));
pd_button(bg, 3, 'Load examples', @(src, evt) pd_onExamples(fig));
b = pd_button(bg, 4, 'Calculate all', @(src, evt) pd_onCalculate(fig));
b.FontWeight = 'bold';
b.BackgroundColor = [0 0.447 0.741];
b.FontColor = [1 1 1];
pd_button(bg, 5, 'Export CSV', @(src, evt) pd_onExport(fig));
pd_button(bg, 6, 'Help & assumptions', @(src, evt) pd_onHelp());

% ---------- 2. units, targets, result text ----------
bottom = uigridlayout(main, [1 3]);
bottom.Layout.Row = 2;
bottom.Layout.Column = 1;
bottom.Padding = [0 0 0 0];
bottom.ColumnWidth = {350, '1x', '1x'};

sp = uipanel(bottom, 'Title', '2.  Units, design targets and result');
sp.Layout.Row = 1;
sp.Layout.Column = 1;
sg = uigridlayout(sp, [8 2]);
sg.ColumnWidth = {150, '1x'};
sg.RowHeight = {22, 22, 22, 22, 22, 22, 18, '1x'};

ddV = pd_dropdown(sg, 1, 'Vmax units', ...
    {['mM/s   (= mol/m' C.cu C.dot 's)'], 'mM/min   (= U/mL of pellet)', 'mM/h'}, ...
    {'mM/s', 'mM/min', 'mM/h'}, @(src, evt) pd_onUnits(fig));
ddC = pd_dropdown(sg, 2, 'Km and S units', ...
    {['mM   (= mol/m' C.cu ')'], 'M', [C.mu 'M']}, ...
    {'mM', 'M', 'uM'}, @(src, evt) pd_onUnits(fig));
ddD = pd_dropdown(sg, 3, 'De units', ...
    {['m' C.sq '/s'], ['cm' C.sq '/s']}, ...
    {'m2/s', 'cm2/s'}, @(src, evt) pd_onUnits(fig));
ddK = pd_dropdown(sg, 4, 'kc units', ...
    {'m/s', 'cm/s', 'mm/s'}, ...
    {'m/s', 'cm/s', 'mm/s'}, @(src, evt) pd_onUnits(fig));
efEta = pd_numberField(sg, 5, ['Min. effectiveness ' C.eta], 0.95, [0.05 0.999], ...
    @(src, evt) pd_clearAll(fig));
efCen = pd_numberField(sg, 6, 'Min. centre conc. (% of surface)', 10, [0 99], ...
    @(src, evt) pd_clearAll(fig));

lr = uilabel(sg, 'Text', 'Result for the selected row', 'FontWeight', 'bold');
lr.Layout.Row = 7;
lr.Layout.Column = [1 2];
ta = uitextarea(sg, 'Editable', 'off', 'Value', {''});
ta.Layout.Row = 8;
ta.Layout.Column = [1 2];

% ---------- 3. plots ----------
ax1 = uiaxes(bottom);
ax1.Layout.Row = 1;
ax1.Layout.Column = 2;
title(ax1, 'Enzyme use vs pellet size');
xlabel(ax1, 'Pellet diameter (mm)');
ylabel(ax1, 'Effectiveness factor \eta');
grid(ax1, 'on');
box(ax1, 'on');

ax2 = uiaxes(bottom);
ax2.Layout.Row = 1;
ax2.Layout.Column = 3;
title(ax2, 'Substrate inside the pellet');
xlabel(ax2, 'r / R   (0 = centre, 1 = surface)');
ylabel(ax2, 'S / S_{surface}');
grid(ax2, 'on');
box(ax2, 'on');

H = struct('tbl', tbl, 'ddV', ddV, 'ddC', ddC, 'ddD', ddD, 'ddK', ddK, ...
    'efEta', efEta, 'efCen', efCen, 'ta', ta, 'ax1', ax1, 'ax2', ax2);
H.results = {};
H.sel = 1;
fig.UserData = H;
tbl.ColumnName = pd_columnNames(H, false);
pd_onExamples(fig);
end

function b = pd_button(parent, col, txt, fcn)
b = uibutton(parent, 'push', 'Text', txt, 'ButtonPushedFcn', fcn);
b.Layout.Row = 1;
b.Layout.Column = col;
end

function dd = pd_dropdown(parent, row, label, items, data, fcn)
lb = uilabel(parent, 'Text', label, 'HorizontalAlignment', 'right');
lb.Layout.Row = row;
lb.Layout.Column = 1;
dd = uidropdown(parent, 'Items', items, 'ItemsData', data, 'ValueChangedFcn', fcn);
dd.Layout.Row = row;
dd.Layout.Column = 2;
end

function ef = pd_numberField(parent, row, label, value, limits, fcn)
lb = uilabel(parent, 'Text', label, 'HorizontalAlignment', 'right');
lb.Layout.Row = row;
lb.Layout.Column = 1;
ef = uieditfield(parent, 'numeric', 'Value', value, 'Limits', limits, ...
    'ValueDisplayFormat', '%.3g', 'ValueChangedFcn', fcn);
ef.Layout.Row = row;
ef.Layout.Column = 2;
end

% ---------------------------- callbacks ----------------------------------
% Table columns: 1 Name | 2 Vmax | 3 Km | 4 S bulk | 5 De | 6 kc
%                7 Max diameter | 8 eta | 9 Sc/Ss | 10 Ss/Sb | 11 Zero-order D | 12 Limited by

function pd_onExamples(fig)
H = fig.UserData;
H.ddV.Value = 'mM/s';
H.ddC.Value = 'mM';
H.ddD.Value = 'm2/s';
H.ddK.Value = 'm/s';
H.tbl.ColumnName = pd_columnNames(H, false);
ex = pd_examples();
H.tbl.Data = [ex, repmat({''}, size(ex, 1), 6)];
H.results = cell(1, size(ex, 1));
H.sel = 1;
fig.UserData = H;
pd_onCalculate(fig);
end

function pd_onAdd(fig)
H = fig.UserData;
D = H.tbl.Data;
n = size(D, 1);
D(n + 1, :) = {sprintf('System %d', n + 1), 0.1, 5, 50, 6e-10, 0, '', '', '', '', '', ''};
H.tbl.Data = D;
H.results{n + 1} = [];
H.sel = n + 1;
fig.UserData = H;
pd_showSelected(fig);
end

function pd_onRemove(fig)
H = fig.UserData;
D = H.tbl.Data;
n = size(D, 1);
if n == 0
    return
end
k = min(max(H.sel, 1), n);
D(k, :) = [];
H.tbl.Data = D;
if k <= numel(H.results)
    H.results(k) = [];
end
H.sel = max(1, min(k, n - 1));
fig.UserData = H;
pd_showSelected(fig);
end

function pd_onSelect(fig, evt)
if isempty(evt.Indices)
    return
end
H = fig.UserData;
H.sel = evt.Indices(1, 1);
fig.UserData = H;
pd_showSelected(fig);
end

function pd_onEdit(fig, evt)
H = fig.UserData;
r = evt.Indices(1);
c = evt.Indices(2);
if c < 2 || c > 6
    pd_showSelected(fig);               % name changed: just refresh
    return
end
v = evt.NewData;
if ischar(v) || isstring(v)
    v = str2double(v);
end
D = H.tbl.Data;
zeroOk = (c == 6);                      % kc may be zero (no film)
if ~isnumeric(v) || ~isscalar(v) || ~isfinite(v) || v < 0 || (v == 0 && ~zeroOk)
    D{r, c} = evt.PreviousData;
    H.tbl.Data = D;
    uialert(fig, 'Enter a positive number (zero is allowed only for kc).', 'Invalid value');
    return
end
D{r, c} = double(v);
D(r, 7:12) = {''};
H.tbl.Data = D;
if r <= numel(H.results)
    H.results{r} = [];
end
fig.UserData = H;
pd_showSelected(fig);
end

function pd_onUnits(fig)
H = fig.UserData;
H.tbl.ColumnName = pd_columnNames(H, false);
pd_clearAll(fig);
end

function pd_clearAll(fig)
H = fig.UserData;
D = H.tbl.Data;
if ~isempty(D)
    D(:, 7:12) = {''};
    H.tbl.Data = D;
end
H.results = cell(1, size(D, 1));
fig.UserData = H;
pd_showSelected(fig);
end

function pd_onCalculate(fig)
H = fig.UserData;
D = H.tbl.Data;
n = size(D, 1);
if n == 0
    uialert(fig, 'Add at least one enzyme-substrate system first.', 'Nothing to calculate');
    return
end
etaTarget = H.efEta.Value;
centreTarget = H.efCen.Value/100;
drawnow;
dlg = uiprogressdlg(fig, 'Title', 'Calculating', ...
    'Message', 'Solving diffusion and reaction in each pellet...');
H.results = cell(1, n);
problems = {};
for k = 1:n
    dlg.Value = (k - 1)/n;
    dlg.Message = sprintf('System %d of %d', k, n);
    try
        p = pd_rowToSI(D(k, :), H);
        r = pd_design(p, etaTarget, centreTarget);
        H.results{k} = r;
        D(k, 7:12) = {pd_num(1e3*r.D), sprintf('%.3f', r.eta), ...
            sprintf('%.1f', 100*r.centreFrac), sprintf('%.1f', 100*r.surfFrac), ...
            pd_num(1e3*r.Dzero), pd_limitName(r.limitedBy)};
    catch err
        D(k, 7:12) = {'error', '', '', '', '', ''};
        problems{end + 1} = sprintf('Row %d: %s', k, err.message); %#ok<AGROW>
    end
end
dlg.Value = 1;
close(dlg);
H.tbl.Data = D;
fig.UserData = H;
pd_showSelected(fig);
if ~isempty(problems)
    uialert(fig, strjoin(problems, newline), 'Some rows could not be calculated');
end
end

function pd_showSelected(fig)
H = fig.UserData;
C = pd_chars();
cla(H.ax1);
cla(H.ax2);
legend(H.ax1, 'off');
legend(H.ax2, 'off');
D = H.tbl.Data;
n = size(D, 1);
if n == 0
    H.ta.Value = {'No systems yet. Press "Add system" or "Load examples".'};
    return
end
k = min(max(H.sel, 1), n);
if k > numel(H.results) || isempty(H.results{k})
    H.ta.Value = {D{k, 1}; ''; 'Press "Calculate all" to size this pellet.'};
    return
end
r = H.results{k};
unitC = pd_unitLabel(H.ddC.Value);
if r.centreTarget > 0
    goal = sprintf('Targets: %s %s %.3g and centre %s %.3g %% of surface', ...
        C.eta, C.ge, r.etaTarget, C.ge, 100*r.centreTarget);
else
    goal = sprintf('Target: %s %s %.3g (no centre requirement)', C.eta, C.ge, r.etaTarget);
end
if strcmp(r.limitedBy, 'centre')
    limit = 'Size set by: centre concentration';
else
    limit = 'Size set by: effectiveness factor';
end
lines = {
    D{k, 1}
    goal
    ''
    sprintf('LARGEST PELLET DIAMETER:  %s mm', pd_num(1e3*r.D))
    sprintf('(radius %s mm)', pd_num(1e3*r.R))
    limit
    ''
    sprintf('Effectiveness factor %s = %.3f', C.eta, r.eta)
    sprintf('Centre conc. = %.1f %% of surface (%s %s)', 100*r.centreFrac, pd_num(r.ratioC*D{k, 3}), unitC)
    sprintf('Surface conc. = %.1f %% of bulk (%s %s)', 100*r.surfFrac, pd_num(r.ratioS*D{k, 3}), unitC)
    };
if isinf(r.Bi)
    lines{end + 1} = 'External film: none (kc = 0)';
else
    lines{end + 1} = sprintf('Film Biot number Bi = kc%sL/De = %.3g', C.dot, r.Bi);
end
lines = [lines; {
    sprintf('Thiele modulus %s = (R/3)%s(Vmax/(Km%sDe)) = %.3g', C.phi, C.sqrt, C.dot, r.phi)
    sprintf('%s = S_bulk/Km = %.3g', C.beta, r.betaB)
    sprintf('Zero-order critical diameter (no film) = %s mm', pd_num(1e3*r.Dzero))
    ''
    pd_regimeNote(r.betaB)
    }];
if r.centreFrac < 0.01
    lines{end + 1} = sprintf(['Note: only %.2g %% of the substrate is left at the centre, so the core ' ...
        'is nearly starved. Raise the minimum centre concentration if substrate must reach the centre.'], ...
        100*r.centreFrac);
end
H.ta.Value = lines;

% effectiveness factor against pellet diameter
ax = H.ax1;
hold(ax, 'on');
plot(ax, 1e3*r.curve.D, r.curve.eta, '-', 'LineWidth', 1.8, 'Color', [0 0.447 0.741]);
plot(ax, [0, 1e3*r.Dplot], r.etaTarget*[1 1], ':', 'LineWidth', 1.2, 'Color', [0 0.447 0.741]);
plot(ax, 1e3*r.D*[1 1], [0 1.05], '--', 'LineWidth', 1.3, 'Color', [0.85 0.325 0.098]);
plot(ax, 1e3*r.Dzero*[1 1], [0 1.05], ':', 'LineWidth', 1.5, 'Color', [0.25 0.25 0.25]);
plot(ax, 1e3*r.D, r.eta, 'o', 'MarkerSize', 7, 'Color', [0.85 0.325 0.098], ...
    'MarkerFaceColor', [0.85 0.325 0.098]);
hold(ax, 'off');
xlim(ax, [0, 1e3*r.Dplot]);
ylim(ax, [0 1.05]);
legend(ax, {'\eta', 'Target \eta', sprintf('Design  %s mm', pd_num(1e3*r.D)), ...
    sprintf('Zero-order limit  %s mm', pd_num(1e3*r.Dzero))}, 'Location', 'southwest');

% substrate profile inside the design pellet and in one twice as large
ax = H.ax2;
hold(ax, 'on');
plot(ax, r.profile.rR, r.profile.SS, '-', 'LineWidth', 1.8, 'Color', [0.85 0.325 0.098]);
plot(ax, r.profile2.rR, r.profile2.SS, '--', 'LineWidth', 1.4, 'Color', [0.45 0.45 0.45]);
hold(ax, 'off');
xlim(ax, [0 1]);
ylim(ax, [0 1.05]);
legend(ax, {sprintf('Design pellet  (\\eta = %.2f)', r.eta), ...
    sprintf('2x larger pellet  (\\eta = %.2f)', r.eta2)}, 'Location', 'southeast');
end

function pd_onExport(fig)
H = fig.UserData;
D = H.tbl.Data;
if isempty(D)
    return
end
[f, folder] = uiputfile({'*.csv', 'CSV file (*.csv)'}, 'Save results', 'pellet_design_results.csv');
figure(fig);
if isequal(f, 0)
    return
end
fid = fopen(fullfile(folder, f), 'w', 'n', 'UTF-8');
if fid < 0
    uialert(fig, 'Could not open the file for writing.', 'Export failed');
    return
end
heads = cellfun(@pd_csvField, pd_columnNames(H, true), 'UniformOutput', false);
fprintf(fid, '%s\n', strjoin(heads, ','));
for k = 1:size(D, 1)
    row = cellfun(@pd_csvField, D(k, :), 'UniformOutput', false);
    fprintf(fid, '%s\n', strjoin(row, ','));
end
fclose(fid);
end

function pd_onHelp()
C = pd_chars();
txt = {
    'WHAT YOU GET'
    'For each enzyme-substrate system: the largest spherical pellet (bead) diameter that still meets both design targets below, so the enzyme inside is used efficiently. Bigger beads handle more easily and give lower pressure drop, so the largest one that meets the targets is the design value.'
    ''
    'INPUTS (one row per system)'
    ['Vmax: maximum rate per unit PELLET volume (enzyme loading ' C.times ' specific activity). 1 U per mL of pellet = 1 mM/min.']
    'Km: Michaelis constant of the immobilised enzyme.'
    'S bulk: substrate concentration in the bulk liquid.'
    'De: effective diffusivity of the substrate inside the pellet.'
    ['kc: external mass-transfer coefficient, the rate at which substrate moves from the bulk liquid to the pellet surface. Enter 0 to ignore this film resistance (surface = bulk).']
    ''
    'DESIGN TARGETS (both must be met)'
    ['1. Minimum effectiveness factor ' C.eta ' = actual rate ' C.div ' rate if all the enzyme saw the surface concentration. ' C.eta ' = 0.95 means 95% of the enzyme''s potential is used.']
    '2. Minimum centre concentration = substrate left at the pellet centre, as % of the surface value, so substrate really reaches the centre. Set it to 0 to size on the effectiveness factor alone.'
    'The "Limited by" column shows which target sets the size.'
    ''
    'MODEL'
    'Steady diffusion with Michaelis-Menten reaction in a sphere, with film resistance at the surface, solved numerically (no zero- or first-order shortcut).'
    'Biot number Bi = kc x L / De compares film and pellet resistance. Bi much greater than 1: film negligible. Bi much less than 1: the film controls.'
    ['Zero-order critical diameter = 2' C.sqrt '(6' C.dot 'De' C.dot 'S/Vmax): the size at which substrate just runs out at the centre if the enzyme works at Vmax everywhere. It ignores the film and is valid only when S >> Km.']
    ''
    'PLOTS'
    ['Left: ' C.eta ' against pellet diameter, with your target, the design point and the zero-order limit.']
    'Right: substrate profile inside the design pellet, and inside a pellet twice as large for comparison.'
    ''
    'ASSUMPTIONS'
    'Spherical pellets, uniform enzyme loading, steady state, constant temperature, De and kc, no inhibition.'
    };
hf = uifigure('Name', 'Pellet Size Designer  -  help', 'Position', [200 120 560 600]);
g = uigridlayout(hf, [1 1]);
uitextarea(g, 'Value', txt, 'Editable', 'off');
end

% ----------------------------- helpers -----------------------------------

function p = pd_rowToSI(row, H)
names = {'Vmax', 'Km', 'S bulk', 'De', 'kc'};
v = zeros(1, 5);
for j = 1:5
    x = row{j + 1};
    if ischar(x) || isstring(x)
        x = str2double(x);
    end
    if j == 5
        bad = ~isnumeric(x) || ~isscalar(x) || ~isfinite(x) || x < 0;
    else
        bad = ~isnumeric(x) || ~isscalar(x) || ~isfinite(x) || x <= 0;
    end
    if bad
        error('PelletDesigner:input', '%s must be a positive number (kc may be 0).', names{j});
    end
    v(j) = double(x);
end
p.Vmax = v(1)*pd_factor(H.ddV.Value);      % -> mol/(m^3 s)
p.Km = v(2)*pd_factor(H.ddC.Value);        % -> mol/m^3
p.Sb = v(3)*pd_factor(H.ddC.Value);        % -> mol/m^3
p.De = v(4)*pd_factor(H.ddD.Value);        % -> m^2/s
p.kc = v(5)*pd_factor(H.ddK.Value);        % -> m/s
end

function f = pd_factor(code)
switch code
    case 'mM/s'
        f = 1;
    case 'mM/min'
        f = 1/60;
    case 'mM/h'
        f = 1/3600;
    case 'mM'
        f = 1;
    case 'M'
        f = 1000;
    case 'uM'
        f = 1e-3;
    case 'm2/s'
        f = 1;
    case 'cm2/s'
        f = 1e-4;
    case 'm/s'
        f = 1;
    case 'cm/s'
        f = 1e-2;
    case 'mm/s'
        f = 1e-3;
    otherwise
        error('PelletDesigner:units', 'Unknown unit "%s".', code);
end
end

function names = pd_columnNames(H, ascii)
C = pd_chars();
v = H.ddV.Value;
c = H.ddC.Value;
d = H.ddD.Value;
k = H.ddK.Value;
if ascii
    etaName = 'eta';
else
    v = pd_unitLabel(v);
    c = pd_unitLabel(c);
    d = pd_unitLabel(d);
    etaName = C.eta;
end
names = {'Name', ['Vmax (' v ')'], ['Km (' c ')'], ['S bulk (' c ')'], ['De (' d ')'], ...
    ['kc (' k ')'], 'Max diameter (mm)', etaName, 'Sc/Ss (%)', 'Ss/Sb (%)', ...
    'Zero-order D (mm)', 'Limited by'};
end

function s = pd_limitName(code)
if strcmp(code, 'centre')
    s = 'centre conc.';
else
    s = 'eta';
end
end

function s = pd_unitLabel(code)
C = pd_chars();
switch code
    case 'uM'
        s = [C.mu 'M'];
    case 'm2/s'
        s = ['m' C.sq '/s'];
    case 'cm2/s'
        s = ['cm' C.sq '/s'];
    otherwise
        s = code;
end
end

function s = pd_regimeNote(beta)
if beta >= 10
    s = 'S >> Km (zero-order regime): the zero-order diameter is a fair check here.';
elseif beta <= 0.1
    s = 'S << Km (first-order regime): the zero-order formula does not apply here.';
else
    s = 'S ~ Km (mixed regime): neither simple formula holds; use the diameter above.';
end
end

function s = pd_num(v)
s = sprintf('%.3g', v);
end

function s = pd_csvField(v)
if ischar(v) || isstring(v)
    s = ['"' strrep(char(v), '"', '""') '"'];
elseif isempty(v)
    s = '';
else
    s = sprintf('%.6g', v);
end
end

function C = pd_chars()
% Special characters built from code points so the file works in any encoding.
C.eta = char(951);
C.phi = char(966);
C.beta = char(946);
C.ge = char(8805);
C.mu = char(181);
C.sq = char(178);
C.cu = char(179);
C.dot = char(183);
C.sqrt = char(8730);
C.times = char(215);
C.div = char(247);
end
