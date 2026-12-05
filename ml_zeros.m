function [zc, zr, info] = ml_zeros(alpha, beta, N, varargin)
%-------------------------------------------------------------------------------
% Computation of the zeros of the two-parameter Mittag-Leffler function
% E_{alpha,beta}(z).
%-------------------------------------------------------------------------------
%   [zc, zr] = ml_zeros(alpha, beta, N) returns
%     zc  complex zeros in the upper half-plane with index n <= N, in
%         decreasing modulus (their conjugates are also zeros)
%     zr  all the real zeros, in decreasing order (positive zeros only for
%         beta < 0; z = 0 for beta = 0, -1, -2, ...)
%   [zc, zr, info] = ml_zeros(...) also returns a struct with
%     stop, collapse  why and where the walk of the complex zeros ended
%     added           zeros added by the completion step
%     tail            far zero of the algebraic tail (x, r, err), or []
%     rmax            largest r = |z|^(1/alpha) of the zeros computed with ml_mb
%   [...] = ml_zeros(alpha, beta, N, 'check', true) also checks the result by
%   the argument principle in |z| < R, R between the two largest complex
%   zeros: info.check = (R, counted, found, complete); warning if they differ.
%
%   Method (see the paper): asymptotic initial values for
%   the zeros n = N..N-3; a walk down the sequence with the saturated
%   (arctangent) Newton iteration; sign-change and asymptotic searches for
%   the real zeros; a far real zero from the algebraic tail when it lies
%   beyond r = 500; and a completion step for zeros of small modulus, checked
%   by the argument principle.
%
%   Tested for 0.1 <= alpha <= 1.995, -6 <= beta <= 15, N <= 80.
%   Warnings: ml_zeros:smallalpha (alpha < 0.1), ml_zeros:range (zeros with
%   r > 550, beyond the validated range of ml_mb), ml_zeros:tail (far zero
%   not accepted), ml_zeros:incomplete (zeros of small modulus not found),
%   ml_zeros:check.
%--------------------------------------------------------------------------
%   AUTHORS: Amparo Gil, Thorsten Neuschel, Javier Segura and Nico M. Temme
%--------------------------------------------------------------------------
    if nargin < 3 || isempty(N), N = 15; end
    if ~(isscalar(alpha) && imag(alpha) == 0 && real(alpha) > 0 && real(alpha) < 2)
        error('ml_zeros:input', 'alpha must be a real number in (0, 2)');
    end
    if ~(isscalar(beta) && imag(beta) == 0 && isfinite(beta))
        error('ml_zeros:input', 'beta must be a real number');
    end
    alpha = real(alpha); beta = real(beta);
    if ~(isscalar(N) && N == round(N) && N >= 4)
        error('ml_zeros:input', 'N must be an integer >= 4');
    end
    if alpha < 0.1
        warning('ml_zeros:smallalpha', ['alpha < 0.1: the algorithms have been tested ' ...
                'for 0.1 <= alpha <= 1.995; the cost grows quickly as alpha decreases']);
    end
    docheck = false;
    for k = 1:2:numel(varargin)
        switch lower(varargin{k})
            case 'check', docheck = logical(varargin{k+1});
            otherwise, error('ml_zeros: unknown option %s', varargin{k});
        end
    end
    a = alpha; b = beta;
    if a == 1 && b == round(b) && b <= 1
        % E_{1,b}(z) = z^(1-b) e^z: no algebraic tail, no zeros except z = 0
        zc = zeros(1, 0); zr = zeros(1, 0); if b <= 0, zr = 0; end
        info = struct('stop', 'alpha = 1, integer beta <= 1: z^(1-beta) e^z', ...
                      'collapse', [], 'added', 0, ...
                      'tail', [], 'rmax', 0, 'check', []);
        return
    end
    % ---------------- complex zeros
    [zc, collapse, reason, Dlast] = complex_zeros(a, b, N);
    % ---------------- real zeros
    zr = [];
    if ~isempty(collapse)
        % discarded if the real iteration does not converge
        [x1, okx] = corrector_real(a, b, collapse, Dlast);
        if okx, zr = [x1, partner_deflation(a, b, x1, Dlast)]; end
    end
    if a >= 4/3
        % search up to the collapse point, even if it was discarded
        if ~isempty(zr), X = 1.05*abs(zr(1));
        elseif ~isempty(collapse), X = 1.05*abs(collapse);
        elseif ~isempty(zc), X = 1.05*abs(zc(end));
        else, X = 50; end
        zr = [zr, real_zeros_seeds(a, b, X)];
    elseif a > 1 || b < a
        zr = [zr, real_zeros_scan(a, b)];
    end
    % zero from the balance of two tail terms; beyond r = 500 it is
    % computed from the tail and added at the end
    [zt, ztail] = tail_tail_zero(a, b);
    if ~isempty(zt), zr = [zr, zt]; end
    zr = [zr, real_zeros_positive(a, b)];            % beta < 0
    % small negative zeros (e.g. close to the origin when beta ~ 0)
    zr = [zr, real_zeros_small(a, b, zr, zc)];
    zr = polish_real(a, b, unique_sorted(zr));
    % close pairs near the extrema of E on the negative axis: two real zeros,
    % or a complex pair close to the axis (near a double root)
    [zx, zcx] = real_extrema_scan(a, b, zr, zc);
    zr = polish_real(a, b, unique_sorted([zr, zx]));
    if ~isempty(zcx)
        zc = sort_desc([zc, zcx]);
    end
    if b <= 0 && b == round(b), zr = [zr, 0]; end    % E(0) = 1/Gamma(b) = 0
    zr = unique_sorted(zr);
    % ---------------- completion of the zeros of small modulus
    [zc, zr, nadd] = complete_small(a, b, zc, zr);
    % range of the evaluator
    rmax = max([abs(zc(:)); abs(zr(:)); 0])^(1/a);
    if rmax > 550
        warning('ml_zeros:range', ['zeros with r = |z|^(1/alpha) up to %.0f: beyond ' ...
                'r = 550, the range in which ml_mb has been validated'], rmax);
    end
    % far zero of the algebraic tail: accepted if its estimated relative
    % error is below 1e-10
    if ~isempty(ztail)
        if ztail.err <= 1e-10
            zr = unique_sorted([zr, ztail.x]);
        else
            warning('ml_zeros:tail', ['zero of the algebraic tail at x = %.6g (r = %.0f) ' ...
                    'not accepted: estimated relative error %.1e'], ztail.x, ztail.r, ztail.err);
        end
    end
    info = struct('stop', reason, 'collapse', collapse, 'added', nadd, ...
                  'tail', [], 'rmax', rmax);
    info.tail = ztail;
    info.check = [];
    if docheck, info.check = check_complete(a, b, zc, zr); end
end

function C = check_complete(a, b, zc, zr)
% a posteriori verification of the computed zeros by the argument principle
    C = struct('R', NaN, 'counted', NaN, 'found', NaN, 'complete', false);
    m0 = 0;
    if b <= 0 && b == round(b)
        while rg(a*m0 + b) == 0, m0 = m0 + 1; end
    end
    mc = sort(abs(zc(:)), 'descend');
    xs = sort(abs(zr(zr < 0 & abs(zr).^(1/a) <= 500)));
    if numel(mc) >= 2
        R = (mc(1) + mc(2))/2;
    elseif numel(xs) >= 2
        j = find(xs <= 0.7*xs(end), 1, 'last');
        if isempty(j) || j == numel(xs), j = numel(xs) - 1; end
        R = (xs(j) + xs(j+1))/2;
    else
        warning('ml_zeros:check', 'too few zeros to choose the radius of the check');
        return
    end
    [nc, R] = count_ok(a, b, R);
    nf = nfound(zc, zr, m0, R);
    C.R = R; C.counted = nc; C.found = nf; C.complete = ~isnan(nc) && nc == nf;
    if isnan(nc)
        warning('ml_zeros:check', 'argument-principle count not reliable at |z| = %.6g', R);
    elseif nc ~= nf
        warning('ml_zeros:check', ['%d zeros in |z| < %.6g by the argument principle, ' ...
                '%d computed'], nc, R, nf);
    end
end
% =====================================================================
function [E, Ep] = EEp(a, b, z)
    R = ml_mb(a, b, z);
    E = R.E; Ep = R.Ep;
end
function E = Eonly(a, b, x)
    R = ml_mb(a, b, complex(x, 0), 'E');
    E = real(R.E);
end
% ------------------------------------------------------------ complex zeros
function k = kmin_of(a, b)
% first k whose tail coefficient 1/Gamma(b - a k) is not (nearly) zero
    tol = 1e-3;
    for k = 1:10000
        x = b - a*k; m = round(x);
        if m > 0 || abs(sin(pi*x)) >= tol, return; end
    end
    error('ml_zeros: no nonzero tail coefficient (alpha = 1, integer beta <= 1?)');
end
function [z, rho] = seed_complex(n, a, b)
% Seed from the balance of the exponential term with the first nonzero tail
% term, or with the next one if that is larger there (near the lines
% beta = alpha k - l)
    km = kmin_of(a, b);
    [z, rho] = seed_k(n, a, b, km);
    k2 = km + 1;
    while k2 < km + 50
        x = b - a*k2;
        if ~(x <= 0 && x == round(x)), break; end
        k2 = k2 + 1;
    end
    g1 = gam(b - a*km); g2 = gam(b - a*k2);
    if isfinite(g1) && isfinite(g2) && g2 ~= 0
        Xtt = abs(g1/g2)^(1/(k2 - km));
        if abs(z) < Xtt, [z, rho] = seed_k(n, a, b, k2); end
    end
end

function [z, rho] = seed_k(n, a, b, k)
    A = a*rg(b - k*a); rho = k*a + 1 - b;
    p = log(A) + 2i*pi*n; w = p - rho*log(p);
    for it = 1:10, w = w - (w + rho*log(w) - p)/(1 + rho/w); end
    z = w^a;
end

function [z, ok] = corrector(a, b, z, D)
%----------------------------------------------------------------------------
% saturated Newton iteration: step d = E/E' with its length reduced to
% (D/pi) atan(pi|d|/D) < D/2. Converged when the step is below 1e-14 |z|, or
% below 1e-10 |z| and no longer decreasing (ill-conditioned zero near a
% double root)
%----------------------------------------------------------------------------
    ok = false; sprev = Inf;
    for it = 1:30
        [E, Ep] = EEp(a, b, z);
        zn = z - sat_step(E/Ep, D); st = abs(zn - z);
        if st < 1e-14*abs(z), z = zn; ok = true; return; end
        if it >= 4 && st < 1e-10*abs(z) && st > 0.5*sprev, z = zn; ok = true; return; end
        z = zn; sprev = st;
    end
end
function s = sat_step(d, D)
% radially saturated step: direction of d, length (D/pi) atan(pi |d|/D)
    if d == 0 || ~isfinite(d), s = d; return; end
    s = d/abs(d)*(D/pi)*atan(pi*abs(d)/D);
end
function u = unit_dir(z, a, rho)
    w = z^(1/a);
    u = 1i*z^(1-1/a)/abs(z^(1-1/a)) * abs(1 + rho/w)/(1 + rho/w);
end
function [zs, collapse, reason, D] = complex_zeros(a, b, N)
    zs = []; collapse = []; rho = 0;
    far = []; Ds = NaN;                 % seeds that converged far from their value
    for n = N:-1:N-3
        [z0, rho] = seed_complex(n, a, b);
        D = abs(seed_complex(n+1, a, b) - z0);
        if isnan(Ds), Ds = D; end
        [z, ok] = corrector(a, b, z0, D);
        if ~ok
            % no convergence close to the negative axis: treat as a collapse
            if abs(imag(z)) < 0.1*abs(z)
                collapse = real(z); reason = 'seed did not converge (treated as collapse)';
                return
            end
            continue
        end
        % convergence to a real zero (alpha close to 2): collapse
        if abs(imag(z)) < 1e-10*abs(z)
            collapse = real(z); reason = 'collapse onto the negative real axis';
            return
        end
        % a zero in the lower half-plane: take its conjugate
        if imag(z) < 0, z = conj(z); end
        % converged to another member of the sequence: set aside
        if abs(z - z0) > 0.5*D
            if ~any(abs(z - far) < 1e-8*abs(z)), far(end+1) = z; end
            continue
        end
        if any(abs(z - zs) < 1e-8*abs(z)), continue; end
        zs(end+1) = z;
    end
    if isempty(zs)                      % no seed close to its zero: use them all
        zs = far;
    end
    if isempty(zs), reason = 'no seed converged'; return; end
    zs = sort_desc(zs);
    if numel(zs) >= 2, D = abs(zs(end) - zs(end-1)); else, D = Ds; end
    reason = 'maximum number of zeros';
    while numel(zs) <= N + 5
        % Delta: distance to the nearest zero (spacing, or 2 Im z)
        Dc = min(D, 2*abs(imag(zs(end))));
        % predictors: a step D along the direction u(z) of the sequence, then
        % the quadratic extrapolation of the last three zeros
        zp = {zs(end) - unit_dir(zs(end), a, rho)*D};
        if numel(zs) >= 3, zp{2} = 3*zs(end) - 3*zs(end-1) + zs(end-2); end
        acc = false; dup = false; conv = false; col = false;
        for c = 1:numel(zp)
            [z, ok] = corrector(a, b, zp{c}, Dc);
            if ~ok, continue; end
            conv = true;
            if abs(imag(z)) < 1e-10*abs(z), col = true; break; end
            % reject a zero already computed
            if imag(z) < 0 || any(abs(z - zs) < 1e-8*abs(z)), dup = true; continue; end
            % reject a zero behind the last one (a jump up the sequence)
            if real(conj(z - zs(end))*(zp{c} - zs(end))) <= 0, dup = true; continue; end
            acc = true; break
        end
        if col
            collapse = real(z); reason = 'collapse onto the negative real axis'; break
        end
        if ~acc
            if dup, reason = 'corrector returned to a computed zero';
            elseif ~conv, reason = 'corrector did not converge';
            end
            break
        end
        zs(end+1) = z; D = abs(zs(end) - zs(end-1));
    end
    zs = fill_gaps(a, b, zs, rho);
end
function zs = fill_gaps(a, b, zs, rho)
% fills the gaps of the sequence (spacing > 1.7 times that of the
% neighbours) by walking upwards from their lower end
    if numel(zs) < 3, return; end
    zs = sort_desc(zs);
    j = 1;
    while j <= numel(zs) - 1
        s = abs(diff(zs));
        ref = [];
        if j > 1, ref(end+1) = s(j-1); end
        if j < numel(s), ref(end+1) = s(j+1); end
        if s(j) <= 1.7*max(ref), j = j + 1; continue; end
        d = max(ref); z = zs(j+1); top = abs(zs(j)); add = [];
        for step = 1:200
            zp = z + unit_dir(z, a, rho)*d;
            [zn, ok] = corrector(a, b, zp, min(d, 2*abs(imag(z))));
            if ~ok || imag(zn) <= 1e-10*abs(zn) || abs(zn) >= top*(1 - 1e-12), break; end
            if any(abs(zn - [zs(:); add(:)]) < 1e-8*abs(zn)), break; end
            add(end+1) = zn; d = abs(zn - z); z = zn;
        end
        if isempty(add), j = j + 1; continue; end
        zs = sort_desc([zs(:); add(:)].');
        j = j + numel(add) + 1;
    end
end
% ------------------------------------------------------------ real zeros
function [x, ok] = corrector_real(a, b, x, D)
% real saturated iteration (same convergence criteria as corrector)
    ok = false; sprev = Inf;
    for it = 1:30
        [E, Ep] = EEp(a, b, complex(x, 0));
        xn = x - (D/pi)*atan((pi/D)*real(E/Ep)); st = abs(xn - x);
        if st < 1e-14*abs(x), x = xn; ok = true; return; end
        if it >= 4 && st < 1e-10*abs(x) && st > 0.5*sprev, x = xn; ok = true; return; end
        x = xn; sprev = st;
    end
end
function x = refine_real(a, b, lo, hi, D, x0)
% arctangent iteration in [lo, hi], with Brent's method as fallback
    x = x0; ok = false;
    for it = 1:8
        [E, Ep] = EEp(a, b, complex(x, 0));
        xn = x - (D/pi)*atan((pi/D)*real(E/Ep));
        if abs(xn - x) < 1e-14*abs(x), x = xn; ok = true; break; end
        x = xn;
    end
    if ~ok || x < lo || x > hi
        if Eonly(a, b, lo)*Eonly(a, b, hi) <= 0
            x = brentq_gst(@(t) Eonly(a, b, t), lo, hi, 4*eps*max(abs(lo), abs(hi)));
        end
    end
end
function b = brentq_gst(f, a, b, xtol, maxiter)
% Brent's method for a zero of f in [a, b], f(a) f(b) <= 0
    if nargin < 4 || isempty(xtol), xtol = 1e-13; end
    if nargin < 5 || isempty(maxiter), maxiter = 100; end
    fa = f(a); fb = f(b);
    if fa == 0, b = a; return, end
    if fb == 0, return, end
    if fa*fb > 0
        error('brentq_gst:bracket', 'f(a) and f(b) must have opposite signs');
    end
    if abs(fa) < abs(fb)
        [a, b] = deal(b, a); [fa, fb] = deal(fb, fa);
    end
    c = a; fc = fa; d = a; mflag = true;
    for it = 1:maxiter
        if fb == 0 || abs(b - a) < xtol
            return
        end
        if fa ~= fc && fb ~= fc
            s = a*fb*fc/((fa - fb)*(fa - fc)) + b*fa*fc/((fb - fa)*(fb - fc)) ...
                + c*fa*fb/((fc - fa)*(fc - fb));
        else
            s = b - fb*(b - a)/(fb - fa);
        end
        lo = (3*a + b)/4; hi = b;
        if lo > hi, [lo, hi] = deal(hi, lo); end
        if ~(s >= lo && s <= hi) ...
                || ( mflag && abs(s - b) >= abs(b - c)/2) ...
                || (~mflag && abs(s - b) >= abs(c - d)/2) ...
                || ( mflag && abs(b - c) < xtol) ...
                || (~mflag && abs(c - d) < xtol)
            s = (a + b)/2;
            mflag = true;
        else
            mflag = false;
        end
        fs = f(s);
        d = c; c = b; fc = fb;
        if fa*fs < 0
            b = s; fb = fs;
        else
            a = s; fa = fs;
        end
        if abs(fa) < abs(fb)
            [a, b] = deal(b, a); [fa, fb] = deal(fb, fa);
        end
    end
end
function xs = partner_deflation(a, b, x1, D)
% second real zero close to x1: arctangent iteration on E(x)/(x - x1)
    xs = [];
    for sg = [1, -1]
        x = x1 + sg*1e-3*max(1, abs(x1)); ok = false;
        for it = 1:30
            [E, Ep] = EEp(a, b, complex(x, 0)); E = real(E); Ep = real(Ep);
            h = 1/(Ep/E - 1/(x - x1));
            xn = x - (D/pi)*atan((pi/D)*h);
            if abs(xn - x) < 1e-14*abs(x), x = xn; ok = true; break; end
            x = xn;
        end
        if ok && abs(x - x1) > 1e-10*abs(x1) && all(abs(x - xs) > 1e-10*abs(x))
            xs(end+1) = x;
        end
    end
end
function z = seed_expexp(k, a, b)
    om = exp(-2i*pi/a); ratio = exp(-2i*pi*(1-b)/a);
    z = ((log(-ratio) + 2i*pi*k)/(1 - om))^a;
end
function Z = real_zeros_seeds(a, b, X)
% exponential-exponential initial values with sign screening
    S = [];
    for k = 1:5000
        s = seed_expexp(k, a, b);
        if abs(s) > 1.2*X, break; end
        if abs(imag(s)) <= 1e-8*abs(s) && real(s) < 0, S(end+1) = real(s); end
    end
    Z = [];
    S = sort(S, 'descend'); ns = numel(S);
    if ns == 0, return; end
    m = zeros(1, ns+1); m(1) = -1e-3;
    for i = 1:ns-1, m(i+1) = 0.5*(S(i) + S(i+1)); end
    if ns > 1, m(ns+1) = S(ns) - 0.5*(S(ns-1) - S(ns)); else, m(2) = 1.5*S(1); end
    fm = arrayfun(@(x) Eonly(a, b, x), m);
    for i = 1:ns
        x0 = S(i);
        if i < ns, D = abs(S(i+1) - x0); elseif i > 1, D = abs(S(i-1) - x0); else, D = abs(x0); end
        fs = Eonly(a, b, x0); subs = zeros(0, 2);
        if fm(i+1)*fs < 0, subs(end+1, :) = [m(i+1), x0]; end
        if fs*fm(i) < 0,   subs(end+1, :) = [x0, m(i)];   end
        for q = 1:size(subs, 1)
            lo = subs(q,1); hi = subs(q,2);
            if size(subs, 1) == 1, x = refine_real(a, b, lo, hi, D, x0);
            else, x = refine_real(a, b, lo, hi, hi - lo, 0.5*(lo + hi)); end
            if abs(x) <= X && all(abs(x - Z) > 1e-10*abs(x)), Z(end+1) = x; end
        end
    end
end

function rmax = rmax_exp(a, b)
%-------------------------------------------------------------------------
% Largest r where the exponential term is not negligible against the tail
%-------------------------------------------------------------------------
    if a <= 1, rmax = 15; return; end
    k1 = kmin_of(a, b); c = cos(pi/a);
    x = b - a*k1;
    lg = -lrgamma(x);
    last = 1;
    for r = 0.1:0.1:400
        if r*c + (1 - b)*log(r) - log(a) + a*k1*log(r) + lg > -7, last = r; end
    end
    rmax = max(1.2*last, 5);
end

function Z = real_zeros_scan(a, b)
%------------------------------------------------------------------
% Sign-change scan on [-rmax^alpha, 0], uniform in r with step 0.5
%------------------------------------------------------------------
    rm = rmax_exp(a, b); rs = 0.5:0.5:rm;
    xs = [0, -(rs.^a)];
    v = zeros(size(xs)); v(1) = rg(b);
    for i = 2:numel(xs), v(i) = Eonly(a, b, xs(i)); end
    Z = [];
    for i = 1:numel(xs)-1
        if v(i)*v(i+1) < 0
            Z(end+1) = refine_real(a, b, xs(i+1), xs(i),...
                       xs(i) - xs(i+1), 0.5*(xs(i) + xs(i+1)));
        end
    end
end
function Z = real_zeros_positive(a, b)
%----------------------------------------------------------------------
% Positive real zeros (only if some coefficient 1/Gamma(a k + b) is
% negative): all lie in (0, X], X from a bound of the series, and in
% r <= 200; sign-change scan uniform in r (and in x for a < 1)
%---------------------------------------------------------------------
    Z = [];
    if b >= 0, return; end
    K = ceil(-b/a) - 1;
    c = arrayfun(@(k) rg(a*k + b), 0:K+5);
    if all(c(1:K+1) >= 0), return; end
    A = sum(abs(c(1:K+1)));
    m = 1:5; cp = c(K+1+m);
    X = max(1, min((A./cp(cp > 0)).^(1./m(cp > 0))));
    % beyond r = 200 the exponential term dominates and E > 0
    rc = min(X^(1/a), 200);
    rs = linspace(0, rc, 400); xs = rs.^a;
    if a < 1                       % also a grid uniform in x
        xs = unique([xs, linspace(0, rc^a, 400)]);
    end
    v = zeros(size(xs)); v(1) = c(1);
    for i = 2:numel(xs), v(i) = Eonly(a, b, xs(i)); end
    for i = 1:numel(xs)-1
        if v(i) == 0 && i > 1
            Z(end+1) = xs(i);
        elseif v(i)*v(i+1) < 0
            Z(end+1) = refine_real(a, b, xs(i), xs(i+1), xs(i+1) - xs(i), ...
                                   0.5*(xs(i) + xs(i+1)));
        end
    end
end
function y = rg(x)
% 1/Gamma(x) for real x (zero at the poles)
    [l, sg] = lrgamma(x); y = sg*exp(l);
end
function g = gam(x)
% Gamma(x) for real x (Inf at the poles)
    [l, sg] = lrgamma(x);
    if sg == 0, g = Inf; else, g = sg*exp(-l); end
end
function v = lgampos(x)
% log Gamma(x) for x > 0; vectorized
    v = zeros(size(x)); k = x >= 12;
    xs = x(k); r = 1./xs; r2 = r.*r;
    ser = r.*(1/12 + r2.*(-1/360 + r2.*(1/1260 + r2.*(-1/1680 + r2.*(1/1188 ...
          + r2.*(-691/360360 + r2/156))))));
    v(k) = (xs - 0.5).*log(xs) - xs + 0.5*log(2*pi) + ser;
    i = find(~k);
    for j = 1:numel(i), v(i(j)) = loggam(x(i(j))); end
end
function [zc, zr, nadd] = complete_small(a, b, zc, zr)
%---------------------------------------------------------------------------
% Completion of the zeros of small modulus: if the argument principle gives
% more zeros in |z| < R0 than found, the missing ones are searched (1) by
% Newton's method from a polar grid, (2) from the minima of |E| in the
% annulus that contains them (located by counts in intermediate disks)
%--------------------------------------------------------------------------
    nadd = 0;
    % R0: between the 3rd and 4th smallest complex zeros (or fallbacks)
    m = sort(abs(zc)); mr = sort(abs(zr(zr ~= 0)));
    if numel(m) >= 4, R0 = (m(3) + m(4))/2;
    elseif numel(m) >= 2, R0 = (m(1) + m(2))/2;
    elseif numel(mr) >= 3, R0 = (mr(2) + mr(3))/2;
    else, return; end
    m0 = 0;                                          % multiplicity of z = 0
    if b <= 0 && b == round(b)
        while rg(a*m0 + b) == 0, m0 = m0 + 1; end
    end
    [nc, R0] = count_ok(a, b, R0);
    if isnan(nc), return; end
    if nfound(zc, zr, m0, R0) >= nc, return; end
    % (1) polar grid, logarithmic radii; for alpha < 0.5 also uniform in
    % w = z^(1/alpha) (small zeros near |z| = 1 with small arguments)
    rads = R0*logspace(-3, log10(0.95), 20); angs = linspace(0, pi, 19);
    if a < 0.5
        rads = unique([rads, 0.97*R0*((1:12)/12).^a]);
        angs = unique([angs, a*linspace(0, pi, 13)]);
    end
    for rr = rads
        for th = angs
            z = rr*exp(1i*th); conv = false;
            for it = 1:50
                [E, Ep] = EEp(a, b, z);
                if Ep == 0, break; end
                dz = E/Ep;
                cap = 0.5*max(abs(z), 1e-3*R0);          % step limited relative to |z|
                if abs(dz) > cap, dz = cap*dz/abs(dz); end
                z = z - dz;
                if abs(z) > R0, break; end
                if abs(dz) < 1e-14*max(1, abs(z)), conv = true; break; end
            end
            if ~conv, continue; end
            [zc, zr, k] = add_zero(zc, zr, z);
            nadd = nadd + k;
            if nfound(zc, zr, m0, R0) >= nc, break; end
        end
        if nfound(zc, zr, m0, R0) >= nc, break; end
    end
    % (2) annulus located by the argument principle, fine grid of |E|
    for round_ = 1:6
        if nfound(zc, zr, m0, R0) >= nc, break; end
        [lo, hi] = deficit_annulus(a, b, zc, zr, m0, R0);
        if isempty(lo), break; end
        [zc, zr, k] = annulus_search(a, b, zc, zr, lo, hi);
        nadd = nadd + k;
        if k == 0, break; end
    end
    zc = sort_desc(zc);
    zr = unique_sorted(zr);
    % warning if zeros are still missing in |z| < R0
    nf = nfound(zc, zr, m0, R0);
    if nf < nc
        warning('ml_zeros:incomplete', ['%d zero(s) in |z| < %.6g not found ' ...
                '(argument principle: %d, found: %d)'], nc - nf, R0, nc, nf);
    end
end

function n = nfound(zc, zr, m0, R)
% Number of known zeros in |z| < R, with multiplicities (conjugates, z = 0)
    n = 2*nnz(abs(zc) < R) + nnz(abs(zr(zr ~= 0)) < R) + m0;
end
function [nc, R] = count_ok(a, b, R)
%---------------------------------------------------------------------------
% Argument-principle count in |z| < R, with R reduced if a zero is close to
% the circle (count not reliable); nc = NaN if no reliable count
%----------------------------------------------------------------------------
    nc = NaN;
    for t = 1:3
        ws = warning('off', 'all');
        [c, I] = ml_count_zeros(a, b, R);
        warning(ws);
        if I.ok, nc = c; return; end
        R = 0.97*R;
    end
end
function [zc, zr, k] = add_zero(zc, zr, z)
%--------------------------------------------------------------------
% Adds z (or its conjugate) if it is not a known zero; k = 1 if added
%--------------------------------------------------------------------
    k = 0;
    if imag(z) < 0, z = conj(z); end
    known = [zc(:); conj(zc(:)); zr(:)];
    if any(abs(known - z) < 1e-8*max(1, abs(z))), return; end
    if abs(imag(z)) < 1e-10*max(1, abs(z))
        zr(end+1) = real(z);
    else
        zc(end+1) = z;
    end
    k = 1;
end
function [lo, hi] = deficit_annulus(a, b, zc, zr, m0, R0)
%-------------------------------------------------------------------
% Annulus lo < |z| < hi with missing zeros (bisection on the radii)
%-------------------------------------------------------------------
    lo = []; hi = [];
    md = unique([abs(zc(:)); abs(reshape(zr(zr ~= 0), [], 1))]);
    md = md(md < R0);
    if isempty(md), rho = R0;
    else, rho = [0.5*md(1); (md(1:end-1) + md(2:end))/2; R0]; end
    rho = unique(rho(:));
    il = 0; ih = numel(rho);                        % deficit at rho(ih) = R0
    while ih - il > 1
        im = floor((il + ih)/2);
        [nc, rm] = count_ok(a, b, rho(im));
        if isnan(nc), return; end
        rho(im) = rm;
        if nc > nfound(zc, zr, m0, rm), ih = im; else, il = im; end
    end
    if il == 0, lo = 0; else, lo = rho(il); end
    hi = rho(ih);
end
function [zc, zr, nadd] = annulus_search(a, b, zc, zr, lo, hi)
%-------------------------------------------------------------------------
% Local minima of |E| on a polar grid of lo < |z| < hi, refined by Newton
%--------------------------------------------------------------------------
    nadd = 0; w = hi - lo;
    nr = 8; nt = min(720, max(90, ceil(pi*hi/(w/4))));
    rr = lo + (1:nr)/(nr + 1)*w; tt = linspace(0, pi, nt);
    if a < 0.5
        % also uniform in w = z^(1/alpha) (see complete_small)
        rl = lo^(1/a); rh = hi^(1/a);
        rr = unique([rr, (rl + (1:nr)/(nr + 1)*(rh - rl)).^a]);
        tt = unique([tt, a*linspace(0, pi, 90)]);
        nr = numel(rr); nt = numel(tt);
    end
    A = zeros(nr + 2, nt + 2) + Inf;
    for i = 1:nr
        for j = 1:nt
            A(i+1, j+1) = abs(Eonly_c(a, b, rr(i)*exp(1i*tt(j))));
        end
    end
    for i = 1:nr
        for j = 1:nt
            v = A(i:i+2, j:j+2); c = v(2, 2); v(2, 2) = Inf;
            if ~(c < min(v(:))), continue; end
            z = rr(i)*exp(1i*tt(j)); conv = false;
            for it = 1:40
                [E, Ep] = EEp(a, b, z);
                if Ep == 0, break; end
                dz = E/Ep;
                if abs(dz) > 0.5*w, dz = 0.5*w*dz/abs(dz); end
                z = z - dz;
                if abs(dz) < 1e-14*max(1, abs(z)), conv = true; break; end
            end
            if ~conv || abs(z) < 0.9*lo || abs(z) > 1.1*hi, continue; end
            [zc, zr, k] = add_zero(zc, zr, z);
            nadd = nadd + k;
        end
    end
end
function E = Eonly_c(a, b, z)
    R = ml_mb(a, b, z, 'E');
    E = R.E;
end

function [zt, far] = tail_tail_zero(a, b)
%---------------------------------------------------------------------
% zero from the balance of the first two nonzero tail terms:
% zt with the evaluator (r <= 500), far from the algebraic tail beyond
%----------------------------------------------------------------------
    zt = []; far = []; ks = []; k = 1;
    while numel(ks) < 2
        x = b - a*k;
        if ~(x <= 0 && x == round(x)), ks(end+1) = k; end
        k = k + 1;
    end
    % ratio of the two coefficients, in logarithmic form
    [l1, s1] = lrgamma(b - a*ks(1)); [l2, s2] = lrgamma(b - a*ks(2));
    if s1 == 0 || s2 == 0, return; end
    if ((-1)^ks(1)*s1)*((-1)^ks(2)*s2) >= 0, return; end   % no sign change
    X = exp((l2 - l1)/(ks(2) - ks(1)));                     % |c2/c1|^(1/(k2-k1))
    if X < 2, return; end
    rlim = 500;                                  % validated range of ml_mb: 550
    if (2*X)^(1/a) <= rlim
        lo = -2*X; hi = -0.5*X;
        if Eonly(a, b, lo)*Eonly(a, b, hi) >= 0, return; end
        zt = refine_real(a, b, lo, hi, hi - lo, -X);
        return
    end
    if X^(1/a) <= rlim                           % bracket shortened to the range
        lo = -rlim^a; hi = -0.5*X;
        if Eonly(a, b, lo)*Eonly(a, b, hi) < 0
            zt = refine_real(a, b, lo, hi, hi - lo, -X);
            return
        end
    end
    far = tail_zero_asym(a, b, X);
    if ~isempty(far) && far.r <= rlim
        % inside the range of the evaluator (small alpha): refine with it
        x0 = far.x; far = [];
        x = corrector_real(a, b, x0, 0.5*abs(x0));
        if isfinite(x) && x < 0 && abs(x)^(1/a) <= rlim
            [E, Ep] = EEp(a, b, complex(x, 0));
            if abs(real(E/Ep)) < 1e-10*abs(x), zt = x; end
        end
    end
end

function [l, sg] = lrgamma(y)
% log|1/Gamma(y)| and sign(1/Gamma(y)) (sg = 0 at the poles y = 0, -1, ...),
% by the reflection formula for y <= 0; vectorized
    l = -Inf(size(y)); sg = zeros(size(y));
    p = y > 0; l(p) = -lgampos(y(p)); sg(p) = 1;
    q = ~p & y ~= round(y);
    m = round(y(q)); sn = sin(pi*(y(q) - m));      % sin(pi y) = (-1)^m sin(pi (y - m))
    l(q) = log(abs(sn)) + lgampos(1 - y(q)) - log(pi);
    sg(q) = sign(sn).*(-1).^m;
end

function far = tail_zero_asym(a, b, X)
%--------------------------------------------------------------------------
% Far zero from the algebraic tail T(x) = sum c_k x^(-k),
% c_k = 1/Gamma(b - a k), truncated where the terms fall below 1e-20 of the
% largest (or at the smallest term); err estimates the relative error from
% rounding, truncation and the exponential term (alpha >= 1)
%---------------------------------------------------------------------------
    far = [];
    Kc = 256; Kmax = 2^17;
    while true
        k = (1:Kc)'; y = b - a*k;
        [lc, sc] = lrgamma(y);
        n = y <= 0; lenv = zeros(size(y));             % envelope (|sin| <= 1)
        lenv(~n) = -lgampos(y(~n)); lenv(n) = lgampos(1 - y(n)) - log(pi);
        % log envelope of the terms at |x| = X
        L = lenv - k*log(X); [~, ko] = min(L);
        [Lm, km] = max(L(1:ko));
        j = find(L(km:ko) < Lm - 46, 1);               % below 1e-20 of the largest
        if ~isempty(j), K = km + j - 1; break; end
        if ko < Kc, K = ko; break; end                 % smallest term
        if Kc >= Kmax, return; end
        Kc = 2*Kc;
    end
    lc = lc(1:K); sc = sc(1:K); lenv = lenv(1:K);
    x = -X; D = X/2; sprev = Inf; ok = false;
    for it = 1:50
        [f, fp] = tail_eval(lc, sc, lenv, x);
        st = sat_step(f/fp, D); xn = x - st; sa = abs(st);
        if ~isfinite(xn), return; end
        if sa < 1e-15*abs(x) || (it >= 4 && sa < 1e-10*abs(x) && sa > 0.5*sprev)
            x = xn; ok = true; break
        end
        x = xn; sprev = sa;
    end
    if ~ok || x > -0.25*X || x < -4*X, return; end
    [~, fp, S, tK, Ls] = tail_eval(lc, sc, lenv, x);
    r = abs(x)^(1/a);
    err = (eps*S + tK)/(abs(fp)*abs(x));
    if a >= 1
        Lexp = -log(a) + (1 - b)*log(r) + r*cos(pi/a);
        err = err + exp(Lexp - Ls)/(abs(fp)*abs(x));
    end
    far = struct('x', x, 'r', r, 'err', err);
end

function [f, fp, S, tK, L] = tail_eval(lc, sc, lenv, x)
% T(x), T'(x) (x < 0), the sum of the moduli of the terms and the envelope of
% the last term, all scaled by exp(-L)
    k = (1:numel(lc))'; lx = log(abs(x));
    Lk = lc - k*lx; L = max(Lk);
    t = sc.*(-1).^k.*exp(Lk - L);                   % c_k x^(-k), x < 0
    f = sum(t); fp = sum(-k.*t)/x; S = sum(abs(t));
    tK = exp(lenv(end) - numel(lc)*lx - L);
end

function z = sort_desc(z)
% Sorted in decreasing modulus
    [~, ii] = sort(abs(z), 'descend'); z = z(ii);
end

function z = unique_sorted(z)
%---------------------------------------------------
% Sorted, merging zeros closer than 1e-8 (relative)
%---------------------------------------------------
    z = sort(z, 'descend'); keep = true(size(z));
    for i = 2:numel(z)
        if abs(z(i) - z(i-1)) <= 1e-8*max(abs(z(i)), 1e-300), keep(i) = false; end
    end
    z = z(keep);
end

function [zr, zc] = real_extrema_scan(a, b, zr0, zc0)
%-----------------------------------------------------------------------
% At each local minimum of |E| without sign change on the negative axis,
% the extremum x_m: two real zeros if E(x_m) changes sign, otherwise a
% complex pair from x_m + i sqrt(2 E/E'')
%-----------------------------------------------------------------------
    zr = []; zc = [];
    if a <= 1 && b >= a, return; end
    neg = zr0(zr0 < 0); X = 0;
    if ~isempty(neg), X = max(abs(neg)); end
    if ~isempty(zc0), X = max(X, min(abs(zc0))); end
    if X == 0, return; end
    rX = X^(1/a); m = min(1500, max(40, ceil(rX/0.5)));
    xs = -(((1:m)/m*rX).^a);
    v = arrayfun(@(x) Eonly(a, b, x), xs);
    known = [zr0(:); zc0(:); conj(zc0(:))];
    for i = 2:m-1
        if ~(v(i-1)*v(i) > 0 && v(i)*v(i+1) > 0 && abs(v(i)) < abs(v(i-1)) && abs(v(i)) < abs(v(i+1)))
            continue
        end
        lo = xs(i+1); hi = xs(i-1); x = xs(i);
        for it = 1:10                                % extremum: E'(x) = 0
            R = mlE(a, b, x); st = real(R.Ep/R.Epp);
            if ~isfinite(st) || x - st < lo || x - st > hi, break; end
            x = x - st;
            if abs(st) < 1e-12*abs(x), break; end
        end
        R = mlE(a, b, x); Em = real(R.E); Epp = real(R.Epp);
        if sign(Em) ~= sign(v(i))                    % two real zeros
            for br = [lo, x; x, hi].'
                xz = refine_real(a, b, br(1), br(2), br(2) - br(1), 0.5*(br(1) + br(2)));
                if xz >= br(1) && xz <= br(2) && all(abs(known - xz) > 1e-8*abs(xz))
                    zr(end+1) = xz; known(end+1) = xz;
                end
            end
        elseif Em/Epp > 0                            % complex pair near the axis
            t = sqrt(2*Em/Epp);
            if t < hi - lo
                [z, ok] = corrector(a, b, complex(x, t), min(2*t, hi - lo));
                if ok && imag(z) > 1e-10*abs(z) && all(abs(known - z) > 1e-8*abs(z))
                    zc(end+1) = z; known(end+1) = z;
                    known(end+1) = conj(z);
                end
            end
        end
    end
end

function R = mlE(a, b, x)
    R = ml_mb(a, b, complex(x, 0));
end

function z = polish_real(a, b, z)
%----------------------------------------------------
% Real saturated iteration on each nonzero real zero
%----------------------------------------------------
    for i = 1:numel(z)
        if z(i) == 0, continue; end
        d = abs(z - z(i)); d(i) = []; d = d(d > 0);
        if isempty(d), D = abs(z(i)); else, D = min([d, abs(z(i))]); end
        [x, ok] = corrector_real(a, b, z(i), D);
        if ok, z(i) = x; end
    end
end

function Z = real_zeros_small(a, b, zr, zc)
%---------------------------------------------------------------------
% Sign-change scan of the negative axis up to the smallest known zero
%----------------------------------------------------------------------
    Z = [];
    if a <= 1 && b >= a, return; end      % completely monotone: no real zeros
    neg = zr(zr < 0);
    if ~isempty(neg), X = min(abs(neg));
    elseif ~isempty(zc), X = min(abs(zc));
    else, X = 10; end
    m = 40; xs = -((1:m)/m*X^(1/a)).^a;
    v = arrayfun(@(x) Eonly(a, b, x), xs);
    g0 = rg(b);
    if g0 ~= 0, xs = [0, xs]; v = [g0, v]; end
    for i = 1:numel(xs)-1
        if v(i)*v(i+1) < 0
            lo = xs(i+1); hi = xs(i);
            if any(neg > lo & neg < hi), continue; end
            x = refine_real(a, b, lo, hi, hi - lo, 0.5*(lo + hi));
            if x >= lo && x <= hi, Z(end+1) = x; end
        end
    end
end

function y = loggam(x)
    lnsqrttwopi = 0.9189385332046727418;
    if x >= 3
        y = (x - 0.5)*log(x) - x + lnsqrttwopi + stirling_large(x);
    elseif x >= 2
        y = (x - 2)*(3 - x)*auxloggam(x - 2) + logoneplusx(x - 2);
    elseif x >= 1
        y = (x - 1)*(2 - x)*auxloggam(x - 1);
    elseif x > 0.5
        y = x*(1 - x)*auxloggam(x) - logoneplusx(x - 1);
    elseif x > 0
        y = x*(1 - x)*auxloggam(x) - log(x);
    else
        y = realmax/1000;
    end
end

function s = stirling_large(x)
    if x < 12
        a = [1.996379051590076518221; -0.17971032528832887213e-2; 0.131292857963846713e-4;
            -0.2340875228178749e-6; 0.72291210671127e-8; -0.3280997607821e-9;
             0.198750709010e-10; -0.15092141830e-11; 0.1375340084e-12;
            -0.145728923e-13; 0.17532367e-14; -0.2351465e-15;
             0.346551e-16; -0.55471e-17; 0.9548e-18; -0.1748e-18;
             0.332e-19; -0.58e-20];
        z = 18/(x*x) - 1;
        s = chepolsum(17, z, a)/(12*x);
    else
        z = 1/(x*x);
        if x < 1000
            c = [0.25721014990011306473e-1; 0.82475966166999631057e-1; -0.25328157302663562668e-2;
                 0.60992926669463371e-3; -0.33543297638406e-3; 0.250505279903e-3;
                 0.30865217988013567769];
            s = ((((((c(6)*z + c(5))*z + c(4))*z + c(3))*z + c(2))*z + c(1))/(c(7) + z)/x);
        else
            s = (((-z*0.000595238095238095238095238095238 + ...
                  0.000793650793650793650793650793651)*z ...
                  - 0.00277777777777777777777777777778)*z + ...
                  0.0833333333333333333333333333333)/x;
        end
    end
end

function g = auxloggam(x)
    dwarf = realmin*1000; giant = realmax/1000; eulmasc = 0.5772156649015328606;
    ak = [-0.98283078605877425496, 0.7611416167043584304e-1, -0.843232496593277796e-2, ...
           0.107949372632860815e-2, -0.14900748003692965e-3, 0.2151239988855679e-4, ...
          -0.319793298608622e-5, 0.48516930121399e-6, -0.7471487821163e-7, ...
           0.1163829670017e-7, -0.182940043712e-8, 0.28969180607e-9, ...
          -0.4615701406e-10, 0.739281023e-11, -0.118942800e-11, 0.19212069e-12, ...
          -0.3113976e-13, 0.506284e-14, -0.82542e-15, 0.13491e-15, ...
          -0.2210e-16, 0.363e-17, -0.60e-18, 0.98e-19, -0.2e-19, 0.3e-20];
    if x < -1
        g = giant;
    elseif abs(x) <= dwarf
        g = -eulmasc;
    elseif abs(x - 1) <= eps
        g = eulmasc - 1;
    elseif x < 0
        g = -(x*(1 + x)*auxloggam(x + 1) + logoneplusx(x))/(x*(1 - x));
    elseif x < 1
        g = chepolsum(25, 2*x - 1, ak);
    elseif x < 1.5
        g = (logoneplusx(x - 1) + (x - 1)*(2 - x)*auxloggam(x - 1))/(x*(1 - x));
    else
        g = (log(x) + (x - 1)*(2 - x)*auxloggam(x - 1))/(x*(1 - x));
    end
end

function s = chepolsum(n, t, ak)
    u0 = 0; u1 = 0; u2 = 0; tt = t + t;
    for k = n:-1:0
        u2 = u1; u1 = u0;
        u0 = tt*u1 - u2 + ak(k+1);
    end
    s = (u0 - u2)/2;
end

function y = logoneplusx(t)
    if t > -0.2928 && t < 0.4142
        p = 1.18920711500272106671749997;
        p = (p - 1)/(p + 1);
        pj = p; ck = pj; p2 = p*p; j = 1; c = 1;
        while abs(c) > 1e-20 && j < 1000
            pj = pj*p2;
            c = pj/(2*j + 1);
            ck(end+1) = c;
            j = j + 1;
        end
        x = t/(2 + t)*(1 + p2)/(2*p);
        y = 4*oddchepolsum(j - 1, x, ck);
    else
        y = log(1 + t);
    end
end

function s = oddchepolsum(n, x, ak)
    if n == 0
        s = ak(1)*x;
    elseif n == 1
        s = x*(ak(1) + ak(2)*(4*x*x - 3));
    else
        y = 2*(2*x*x - 1);
        r = ak(n+1);
        h = ak(n) + r*y;
        k = n - 2;
        while k >= 0
            sv = r; r = h;
            h = ak(k+1) + r*y - sv;
            k = k - 1;
        end
        s = x*(h - r);
    end
end
