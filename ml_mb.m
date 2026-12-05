function [res, info] = ml_mb(alpha, beta, z, what)
%---------------------------------------------------------------------------
% Computation of the two-parameter Mittag-Leffler function E_{alpha,beta}(z)
% and six derivatives, for 0 < alpha < 2, real beta and complex z.
%----------------------------------------------------------------------------
%   res = ml_mb(alpha, beta, z) returns a struct with
%     E, Ep, Epp    E and its first and second derivatives in z
%     dEda, dEdb    derivatives of E in alpha and beta
%     dEpda, dEpdb  derivatives of E' in alpha and beta
%   res = ml_mb(alpha, beta, z, 'E') computes only res.E (cheaper).
%   [res, info] = ml_mb(...) also returns info.method, the representation
%   used. For real z the results are real.
%
%   Method (see the paper): the power series where it is well conditioned;
%   otherwise the Mellin-Barnes integral
%       E(z) = 1/(2 pi i) int pi (-z)^(-s) / (sin(pi s) Gamma(beta - alpha s)) ds
%   on a contour through the saddle point (parabola or vertical line), plus
%   residues (terms of the series or of the algebraic tail) where useful.
%
%   Accuracy: against high-precision values at a large number of points with
%   0.01 <= alpha <= 1.995 and r = |z|^(1/alpha) <= 550, the median relative
%   errors were 2e-15 to 5e-15, and the maximum 5.9e-12 (each function
%   relative to the larger of its modulus and |E|).
%--------------------------------------------------------------------------------
%   AUTHORS: Amparo Gil, Thorsten Neuschel, Javier Segura and Nico M. Temme
%--------------------------------------------------------------------------------
    if nargin < 4 || isempty(what), what = 'all'; end
    if ~(isscalar(alpha) && imag(alpha) == 0 && real(alpha) > 0 && real(alpha) < 2)
        error('ml_mb:input', 'alpha must be a real number in (0, 2)');
    end
    if ~(isscalar(beta) && imag(beta) == 0 && isfinite(beta))
        error('ml_mb:input', 'beta must be a real number');
    end
    alpha = real(alpha); beta = real(beta);
    if ~(isscalar(z) && isfinite(z))
        error('ml_mb:input', 'z must be a finite scalar');
    end
    [res, info] = mb_main(alpha, beta, z, what);
    % real z: real values
    if imag(z) == 0
        fn = fieldnames(res);
        for q = 1:numel(fn), res.(fn{q}) = real(res.(fn{q})); end
    end
end

function [res, info] = mb_main(alpha, beta, z, what)
    onlyE = strcmpi(what, 'E');
    z = complex(z);
    a = alpha; b = beta;
    if z == 0
        res = struct('E', rg(b));
        if ~onlyE
            res.Ep = rg(a+b); res.Epp = 2*rg(2*a+b);
            res.dEda = 0; res.dEdb = -psirg(b);
            res.dEpda = -psirg(a+b); res.dEpdb = -psirg(a+b);
        end
        info = struct('method', 'z=0');
        return
    end
    % Im z < 0: E(conj z) = conj E(z)
    if imag(z) < 0
        [res, info] = mb_main(alpha, beta, conj(z), what);
        f = fieldnames(res);
        for q = 1:numel(f), res.(f{q}) = conj(res.(f{q})); end
        info.method = [info.method, ' (conj)'];
        return
    end
    r = abs(z)^(1/a); th = angle(z);
    % Power series (r < 15, or close to the positive axis), accepted if its
    % condition number sum|t_k|/|sum t_k| is at most 100
    if r < 15 || (r/a <= 1000 && abs(th) < a*pi && r*(1 - cos(th/a))/log(10) <= 0.5)
        [T, cost, cnd, cndq, spreadE, Aser] = series7(a, b, z, onlyE);
        % r <= 1: also accepted if only E is ill conditioned (near a zero of
        % E) and its terms do not spread (sum|t_k| <= 10 max|t_k|)
        if cnd <= 100 || (r <= 1 && spreadE <= 10 && all(cndq(2:end) <= 100))
            [res, info] = mb_pack(T, onlyE, 'series', cost);
            return
        end
        scost = cost;       % series rejected: Mellin-Barnes below
        Tser = T;           % kept as a fallback and as a check
    else
        scost = 0; Tser = []; Aser = [];
    end
    % negative real axis: symmetric integrand, half of the contour
    if imag(z) == 0 && real(z) < 0
        [T, cost, meth] = neg_real_axis(a, b, real(z), onlyE);
        [res, info] = mb_pack(guard_series(T, Tser, Aser), onlyE, meth, cost + scost);
        return
    end
    % no exponential term (0 < alpha < 1, |arg z| >= alpha*pi): vertical line
    if a < 1 && abs(th) >= a*pi
        [T, cost] = noexp(a, b, z, onlyE);
        [res, info] = mb_pack(guard_series(T, Tser, Aser), onlyE, 'MB-vertical', cost + scost);
        return
    end
    s = find_saddle(a, b, z);
    if isempty(s)
        % No saddle: the series if the vertical line is not valid, otherwise
        % the vertical line Re s = 1/2
        if abs(th) - a*pi/2 <= 0.2 && ~isempty(Tser)
            [res, info] = mb_pack(Tser, onlyE, 'series (fallback)', scost);
            return
        end
        if abs(th) - a*pi/2 <= 0.2
            warning('ml_mb:fallback', 'no saddle point found at z = %g%+gi; result may be inaccurate', real(z), imag(z));
        end
        [T, cost] = noexp(a, b, z, onlyE);
        [res, info] = mb_pack(guard_series(T, Tser, Aser), onlyE, 'MB-vertical(fallback)', cost + scost);
        return
    end
    % Saddle close to the positive real axis: vertical line, if the decay
    % rate |arg z| - alpha*pi/2 on it exceeds lmin
    if a <= 1, rel = 0.25; lmin = min(0.2, a*pi/4); else, rel = 0.05; lmin = 0.8; end
    if real(s) > 0.5 && abs(imag(s)) < max(3, rel*real(s)) && abs(th) - a*pi/2 > lmin
        [T, cost] = vertical_saddle(a, b, z, s, onlyE);
        [res, info] = mb_pack(guard_series(T, Tser, Aser), onlyE, 'MB-vertical(saddle)', cost + scost);
        return
    end
    [T, cost, meth] = saddle_parabola(a, b, z, s, onlyE);
    [res, info] = mb_pack(guard_series(T, Tser, Aser), onlyE, meth, cost + scost);
end

function [T, cost, meth] = saddle_parabola(a, b, z, s, onlyE)
%--------------------------------------------------------------------------
% Parabola through the saddle, vertex at 1/2, shifted to the right (tail
% residues) or to the left (series residues)
%--------------------------------------------------------------------------
    c0 = (0.5 - real(s)) / max(abs(imag(s)), 1e-8)^2;
    if c0 > 2 && real(s) < -1
        m = max(floor(-(real(s) + 1) - 0.5), 0); x0 = -m - 0.5;   % margin 1 from the saddle
        S = series_part(a, b, z, m, onlyE);
        [I, n, p] = quad7(a, b, z, x0, s, onlyE);
        if any(isnan(I)), [T, cost, meth] = parabola_fallback(a, b, z, onlyE, p); return; end
        T = S + I; cost = n + p + m + 1; meth = 'MB-saddle(left)';
        return
    end
    shift = 0.5;
    kopt = abs(z)^(1/a)/a;
    target = real(s) + max(1, shift*abs(imag(s)));
    k = floor(min(target, max(kopt - 3, real(s) + 1)));
    k = max(k, 0);
    x0 = k + 0.5;
    if x0 <= real(s)
        k = floor(real(s)) + 1; x0 = k + 0.5;
    end
    [T, nt] = tail_sums(a, b, z, k, onlyE);
    lsad = real(log_f(s, a, b, logmz(z)));
    if nt > 0 && abs(T(1)) > 0 && lsad < log(1e-18*abs(T(1)))
        cost = nt; meth = 'asymptotic (tail)';
        return
    end
    [I, n, p] = quad7(a, b, z, x0, s, onlyE);
    if any(isnan(I)), [T, cost, meth] = parabola_fallback(a, b, z, onlyE, p); return; end
    T = T + I; cost = n + p + nt;
    if k > 0, meth = 'MB-saddle(right)'; else, meth = 'MB-saddle'; end
end

function [T, cost] = vertical_saddle(a, b, z, s, onlyE)
%---------------------------------------------------------------------------
% Saddle close to the positive real axis: tail residues up to floor(Re s*)
% if the integral is negligible, otherwise vertical line through 1/2
%-------------------------------------------------------------------------
    k = max(floor(real(s)), 0); lmz = logmz(z);
    lx = real(log_f(complex(k + 0.5, 0), a, b, lmz)); ls = real(log_f(s, a, b, lmz));
    [T, cost] = tail_or_vertical(a, b, z, k, max(lx, ls), onlyE, []);
end

function [T, cost] = tail_or_vertical(a, b, z, k, lmax, onlyE, xsym)
%------------------------------------------------------------------------
% Residues at s = 1..k alone if the integral is negligible and their sums
% are well conditioned; otherwise the vertical line Re s = 1/2
%------------------------------------------------------------------------
    [T, nt, cnd] = tail_sums(a, b, z, k, onlyE);
    % size of the integral on Re s = k+1/2, from samples of the integrand
    np_ = 0;
    if nt > 0 && abs(T(1)) > 0 && cnd <= 100 && exp_bound(a, b, z) < 1e-18*abs(T(1))
        [Lq, np_] = tail_integral_bound(a, b, z, k, onlyE);
        Lq(1) = max(Lq(1), lmax);
        if all(Lq(:) < log(1e-18*max(abs(T(:)), realmin)))
            cost = nt + np_; return
        end
    end
    if nargin < 7 || isempty(xsym)
        [T, n] = vertical7(a, b, z, 0.5, onlyE);
    else
        [T, n] = vertical7_sym(a, b, xsym, 0.5, onlyE);
    end
    cost = n + nt + np_;
end
function [Lq, np_] = tail_integral_bound(a, b, z, k, onlyE)
%------------------------------------------------------------------
% Log of an estimate of int |f phi_q| dt on Re s = k+1/2 (q = 1..7)
%------------------------------------------------------------------
    tt = [-2.^(6:-1:-1), 2.^(-1:6)]; np_ = numel(tt);
    ss = complex((k + 0.5)*ones(size(tt)), tt);
    L = real(log_f(ss, a, b, logmz(z))); m = max(L);
    e = exp(L - m); W = sum(diff(tt).*(e(1:end-1) + e(2:end)))/2;
    Lq = m + log(W + 1);
    if ~onlyE
        ps = abs(dgamma(b - a*ss)); as = abs(ss); az = abs(z);
        phi = [ones(size(as)); as/az; as.*abs(ss + 1)/az^2; as.*ps; ps; ...
               as.^2.*ps/az; as.*ps/az];
        Lq = Lq + log(max(phi, [], 2));
    end
end
function [T, cost, meth] = parabola_fallback(a, b, z, onlyE, p)
%------------------------------------------------------------------------
% Degenerate parabola: vertical line Re s = 1/2 if valid, otherwise NaN
%------------------------------------------------------------------------
    if abs(angle(z)) - a*pi/2 > 0.2
        [T, n] = vertical7(a, b, z, 0.5, onlyE);
        cost = n + p; meth = 'MB-vertical(fallback)';
    else
        nq = 7; if onlyE, nq = 1; end
        T = NaN(nq, 1); cost = p; meth = 'failed (degenerate parabola)';
        warning('ml_mb:failed', 'degenerate contour at z = %g%+gi: NaN returned', real(z), imag(z));
    end
end
function [T, cost, meth] = neg_real_axis(a, b, x, onlyE)
% z = x < 0: f(conj s) = conj f(s); only half of the contour is needed
    z = complex(x, 0);
    % alpha <= 1.1: symmetric vertical line
    if a <= 1.1
        k = max(floor(abs(x)^(1/a)/a), 0);
        lx = real(log_f(complex(k + 0.5, 0), a, b, logmz(z)));
        [T, cost] = tail_or_vertical(a, b, z, k, lx, onlyE, x);
        meth = 'MB-vertical(sym)';
        return
    end
    s = find_saddle(a, b, z);
    if isempty(s) || abs(imag(s)) < 1e-6*max(1, abs(s))
        % no saddle or a real one: symmetric vertical line Re s = 1/2
        [T, cost] = vertical7_sym(a, b, x, 0.5, onlyE); meth = 'MB-vertical(sym,fallback)'; return
    end
    c0 = (0.5 - real(s)) / max(abs(imag(s)), 1e-8)^2;
    if c0 > 2 && real(s) < -1
        m = max(floor(-(real(s) + 1) - 0.5), 0); x0 = -m - 0.5;   % margin 1 from the saddle
        T = series_part(a, b, z, m, onlyE); nt = m + 1;
    else
        kopt = abs(z)^(1/a)/a;
        target = real(s) + max(1, 0.5*abs(imag(s)));
        k = floor(min(target, max(kopt - 3, real(s) + 1))); k = max(k, 0);
        x0 = k + 0.5;
        if x0 <= real(s), k = floor(real(s)) + 1; x0 = k + 0.5; end
        [T, nt] = tail_sums(a, b, z, k, onlyE);
        lsad = real(log_f(s, a, b, logmz(z)));
        if nt > 0 && abs(T(1)) > 0 && lsad < log(1e-18*abs(T(1)))
            cost = nt; meth = 'asymptotic (tail)'; return
        end
    end
    [I, n, p] = quad7_sym(a, b, x, x0, s, onlyE);
    if any(isnan(I))
        % degenerate parabola: symmetric vertical line Re s = 1/2
        [T, n] = vertical7_sym(a, b, x, 0.5, onlyE);
        cost = n + p + nt; meth = 'MB-vertical(sym,fallback)'; return
    end
    T = T + I; cost = n + p + nt; meth = 'MB-saddle(sym)';
end

function B = exp_bound(a, b, z)
%------------------------------------------------------------
% Bound of the exponential term (zero if it does not exist)
%------------------------------------------------------------
    r = abs(z)^(1/a); th = abs(angle(z));
    if th > a*pi + 1e-12, B = 0; return; end
    B = exp(min(r*cos(th/a), 700))*r^(1-b)*(1 + r*log(max(r,1)))/a;
end

function T = guard_series(T, Tser, Aser)
%---------------------------------------------------------------
% Check of the Mellin-Barnes result against the rejected series
%----------------------------------------------------------------
    if isempty(Tser), return; end
    tol = 1e4*eps*Aser + realmin;
    bad = ~(abs(T - Tser) <= tol);
    T(bad) = Tser(bad);
end

% =====================================================================
function [res, info] = mb_pack(T, onlyE, meth, ~)
    res.E = T(1);
    if ~onlyE
        res.Ep = T(2); res.Epp = T(3); res.dEda = T(4); res.dEdb = T(5);
        res.dEpda = T(6); res.dEpdb = T(7);
    end
    info = struct('method', meth);
end

% ------------------------------------------------------------ special functions
function v = log_sin_pi(s)
% log(sin(pi s)) modulo 2*pi*i, without overflow
    if isscalar(s)
        y = imag(s);
        if y >= 1
            v = log(0.5) + 0.5i*pi - 1i*pi*s;
            if y < 6
                w = exp(2i*pi*s);
                v = v - w*(1 + w*(1/2 + w*(1/3 + w*(1/4 + w*(1/5 + w/6)))));
            end
        elseif y <= -1
            v = log(0.5) - 0.5i*pi + 1i*pi*s;
            if y > -6
                w = exp(-2i*pi*s);
                v = v - w*(1 + w*(1/2 + w*(1/3 + w*(1/4 + w*(1/5 + w/6)))));
            end
        else
            v = log(sin(pi*s));
        end
        return
    end
    v = complex(zeros(size(s))); y = imag(s);
    m = y >= 1;
    if any(m(:))
        sp = s(m); vv = log(0.5) + 0.5i*pi - 1i*pi*sp;
        k = imag(sp) < 6;
        if any(k(:))
            w = exp(2i*pi*sp(k));
            vv(k) = vv(k) - w.*(1 + w.*(1/2 + w.*(1/3 + w.*(1/4 + w.*(1/5 + w/6)))));
        end
        v(m) = vv;
    end
    m = y <= -1;
    if any(m(:))
        sp = s(m); vv = log(0.5) - 0.5i*pi + 1i*pi*sp;
        k = imag(sp) > -6;
        if any(k(:))
            w = exp(-2i*pi*sp(k));
            vv(k) = vv(k) - w.*(1 + w.*(1/2 + w.*(1/3 + w.*(1/4 + w.*(1/5 + w/6)))));
        end
        v(m) = vv;
    end
    m = abs(y) < 1;
    if any(m(:)), v(m) = log(sin(pi*s(m))); end
end

function v = log_gamma(x)
% log Gamma(x) modulo 2*pi*i, complex x (Stirling, shift, reflection)
    if isscalar(x)
        if real(x) < 0.5
            v = log(pi) - log_sin_pi(x) - log_gamma(1 - x);
            return
        end
        p = 1; m = 0;
        while abs(x) < 12
            p = p*x; x = x + 1; m = m + 1;
        end
        r = 1/x; r2 = r*r;
        ser = r*(1/12 + r2*(-1/360 + r2*(1/1260 + r2*(-1/1680 + r2*(1/1188 ...
              + r2*(-691/360360 + r2/156))))));
        v = (x - 0.5)*log(x) - x + 0.5*log(2*pi) + ser;
        if m > 0, v = v - log(p); end
        return
    end
    v = complex(zeros(size(x)));
    rf = real(x) < 0.5;
    if any(rf(:))
        xr = x(rf);
        v(rf) = log(pi) - log_sin_pi(xr) - log_gamma(1 - xr);
    end
    nr = ~rf;
    if any(nr(:))
        xs = x(nr); p = ones(size(xs));
        k = abs(xs) < 12;
        while any(k(:))
            p(k) = p(k).*xs(k); xs(k) = xs(k) + 1; k = abs(xs) < 12;
        end
        r = 1./xs; r2 = r.*r;
        ser = r.*(1/12 + r2.*(-1/360 + r2.*(1/1260 + r2.*(-1/1680 + r2.*(1/1188 ...
              + r2.*(-691/360360 + r2/156))))));
        v(nr) = (xs - 0.5).*log(xs) - xs + 0.5*log(2*pi) + ser - log(p);
    end
end

function v = dgamma(x)
% digamma psi(x), complex x
    if isscalar(x)
        if real(x) < 0.5
            v = dgamma(1 - x) - pi/tan(pi*x);
            return
        end
        acc = 0;
        while abs(x) < 12
            acc = acc + 1/x; x = x + 1;
        end
        r = 1/x; r2 = r*r;
        ser = r2*(1/12 + r2*(-1/120 + r2*(1/252 + r2*(-1/240 + r2*(1/132 ...
              + r2*(-691/32760 + r2/12))))));
        v = log(x) - 0.5*r - ser - acc;
        return
    end
    v = complex(zeros(size(x)));
    rf = real(x) < 0.5;
    if any(rf(:))
        xr = x(rf);
        v(rf) = dgamma(1 - xr) - pi./tan(pi*xr);
    end
    nr = ~rf;
    if any(nr(:))
        xs = x(nr); acc = zeros(size(xs));
        k = abs(xs) < 12;
        while any(k(:))
            acc(k) = acc(k) + 1./xs(k); xs(k) = xs(k) + 1; k = abs(xs) < 12;
        end
        r = 1./xs; r2 = r.*r;
        ser = r2.*(1/12 + r2.*(-1/120 + r2.*(1/252 + r2.*(-1/240 + r2.*(1/132 ...
              + r2.*(-691/32760 + r2/12))))));
        v(nr) = log(xs) - 0.5*r - ser - acc;
    end
end

function r = rg(x)
% 1/Gamma(x) for real x (exact zero at non-positive integers)
    if x <= 0 && x == round(x)
        r = 0;
    elseif x >= 0.5
        r = 1/gammagst(x);
    else
        m = round(x);                       % reflection, sin(pi x) reduced exactly
        r = (-1)^m*sin(pi*(x - m))*gammagst(1 - x)/pi;
    end
    if ~isfinite(r), r = 0; end
end

function r = psirg(x)
% psi(x)/Gamma(x) for real x, with the limit (-1)^(n+1) n! at x = -n
    if x <= 0 && x == round(x)
        n = -x; r = (-1)^(n+1)*prod(1:n);
    else
        r = real(dgamma(complex(x)))*rg(x);
    end
end

function v = log_f(s, a, b, lmz)
    v = log(pi) - log_sin_pi(s) - log_gamma(b - a*s) - s*lmz;
end

function s1 = find_saddle(a, b, z)
%---------------------------------------------------------------------------
% Saddle of the MB integrand: -pi cot(pi s) + a psi(b - a s) = log(-z), by
% the secant method from s* ~ (beta - z^(1/alpha))/alpha
%----------------------------------------------------------------------------
    lmz = logmz(z);
    base = (b - z^(1/a))/a;
    for d = [0, 0.5-0.3i, 0.5+0.3i, -0.5-0.3i, 0.25-1i]
        s0 = base + d; s1 = s0 + 1e-6*(1+1i);
        f0 = seq(s0, a, b, lmz);
        for it = 1:100
            f1 = seq(s1, a, b, lmz);
            if ~isfinite(f1) || f1 == f0, break; end
            s2 = s1 - f1*(s1 - s0)/(f1 - f0);
            if abs(s2 - s1) < 1e-14*max(1, abs(s2)), s1 = s2; break; end
            s0 = s1; f0 = f1; s1 = s2;
        end
        r = abs(seq(s1, a, b, lmz));
        if isfinite(r) && r < 1e-8 && abs(s1) < 1e12, return; end
    end
    s1 = [];
end
function v = logmz(z)
% Log(-z) = log|z| + i (arg z - pi): the limit from Im z > 0 on the
% positive real axis (the principal value would give +pi there)
    v = log(abs(z)) + 1i*(angle(z) - pi);
end
function v = seq(s, a, b, lmz)
    v = -pi/tan(pi*s) + a*dgamma(b - a*s) - lmz;
end

function [T, nt, cnd] = tail_sums(a, b, z, k, onlyE)
%-------------------------------------------------------------------------
% Residues at s = 1..k: terms -z^(-j)/Gamma(b - a j) of the algebraic tail
% and their derivatives, in log form; cnd = max of sum|t_j|/|sum t_j|
%-------------------------------------------------------------------------
    nq = 7; if onlyE, nq = 1; end
    T = zeros(nq,1); A = zeros(nq,1); small = 0; nt = 0; lz = log(z);
    for j = 1:k
        x = b - a*j; nt = nt + 1;
        if x <= 0 && x == round(x)
            zr = 0; zpr = z^(-j)*psirg(x);
        else
            zr = exp(-j*lz - log_gamma(complex(x)));
            zpr = dgamma(complex(x))*zr;
        end
        t = -zr;
        tq = zeros(nq,1); tq(1) = t;
        if ~onlyE
            tq(2) = j*zr/z;      tq(3) = -j*(j+1)*zr/z^2;
            tq(4) = -j*zpr;      tq(5) = zpr;
            tq(6) = j*j*zpr/z;   tq(7) = -j*zpr/z;
        end
        T = T + tq; A = A + abs(tq);
        if j > 3 && abs(t) < 1e-18*max(abs(T(1)), realmin)
            small = small + 1;
            if small >= 3, break; end
        else
            small = 0;
        end
    end
    if nt > 0, cnd = max(A ./ max(abs(T), realmin)); else, cnd = 1; end
end
function S = series_part(a, b, z, m, onlyE)
%------------------------------------------------------------
% Residues at s = 0..-m: terms j = 0..m of the power series
%------------------------------------------------------------
    nq = 7; if onlyE, nq = 1; end
    S = zeros(nq,1); lz = log(z);
    for j = 0:m
        x = a*j + b;
        if x <= 0 && x == round(x)
            zr = 0; zpr = z^j*psirg(x);
        else
            zr = exp(j*lz - log_gamma(complex(x)));
            zpr = dgamma(complex(x))*zr;
        end
        S(1) = S(1) + zr;
        if ~onlyE
            if j >= 1
                S(2) = S(2) + j*zr/z; S(6) = S(6) - j*j*zpr/z; S(7) = S(7) - j*zpr/z;
            end
            if j >= 2, S(3) = S(3) + j*(j-1)*zr/z^2; end
            S(4) = S(4) - j*zpr; S(5) = S(5) - zpr;
        end
    end
end
function [T, cost, cnd, cndq, spreadE, A] = series7(a, b, z, onlyE)
%-------------------------------------------------------------------
% Power series, terms in log form
%--------------------------------------------------------------------
    nq = 7; if onlyE, nq = 1; end
    T = zeros(nq,1); A = zeros(nq,1); M = zeros(nq,1); lz = log(z); k = 0; peak = abs(z)^(1/a)/a;
    while true
        x = a*k + b;
        if x <= 0 && x == round(x)
            zr = 0; zpr = z^k*psirg(x);
        elseif k == 0
            zr = rg(x); zpr = psirg(x);
        else
            zr = exp(k*lz - log_gamma(complex(x))); zpr = dgamma(complex(x))*zr;
        end
        t = zeros(nq,1); t(1) = zr;
        if ~onlyE
            if k >= 1
                t(2) = k*zr/z; t(6) = -k*k*zpr/z; t(7) = -k*zpr/z;
            end
            if k >= 2, t(3) = k*(k-1)*zr/z^2; end
            t(4) = -k*zpr; t(5) = -zpr;
        end
        T = T + t; A = A + abs(t); M = max(M, abs(t));
        % x > 1: a term that vanishes at a pole of Gamma must not stop the series
        if k > 20 && k > peak && x > 1 && abs(zr)*(k+1)^2 < 1e-17*max(abs(T(1)), realmin), break; end
        k = k + 1;
        if k > 200000, break; end
    end
    cost = k + 1;
    cndq = A ./ max(abs(T), realmin); cnd = max(cndq);
    spreadE = A(1)/max(M(1), realmin);       % sum|t_k| / max|t_k| for E
end

function [T, cost] = noexp(a, b, z, onlyE)
%-----------------------------------------------------------------
% No exponential term: tail to its smallest term, or vertical line
%------------------------------------------------------------------
    k = max(floor(abs(z)^(1/a)/a), 0);
    lx = real(log_f(complex(k + 0.5, 0), a, b, logmz(z)));
    [T, cost] = tail_or_vertical(a, b, z, k, lx, onlyE, []);
end

function [I, nodes] = vertical7(a, b, z, x0, onlyE, epsI)
%----------------------------------------------------------------------
% MB integral on Re s = x0 with t = sinh(v), to relative tolerance epsI
%----------------------------------------------------------------------
    if nargin < 6 || isempty(epsI), epsI = 1e-15; end
    tolq = epsI; margin = 6; accept = 3*sqrt(epsI); maxlev = 6;
    lmz = logmz(z); L = -log(tolq);
    phi = angle(-z); rate = max(pi - a*pi/2 - abs(phi), 1e-3);
    vmax = asinh(vwindow(L, rate, b - a*x0, onlyE));
    h = 2*pi*asin(0.5)/(L + margin);
    nq = 7; if onlyE, nq = 1; end
    n = 2*ceil(vmax/h); hh = 2*vmax/n;
    F = vnode(-vmax + (0:n)*hh, x0, a, b, z, lmz, onlyE);
    nodes = n + 1;
    T = hh*(0.5*(F(:,1) + F(:,end)) + sum(F(:,2:end-1), 2));
    for lev = 1:maxlev
        T2 = 2*hh*(0.5*(F(:,1) + F(:,end)) + sum(F(:,3:2:end-2), 2));
        if all(abs(T - T2) < accept*max(abs(T), realmin)), break; end
        hh = hh/2;
        Fm = vnode(-vmax + (2*(1:n)-1)*hh, x0, a, b, z, lmz, onlyE);
        G = zeros(nq, 2*n+1); G(:,1:2:end) = F; G(:,2:2:end) = Fm; F = G;
        nodes = nodes + n; n = 2*n;
        T = hh*(0.5*(F(:,1) + F(:,end)) + sum(F(:,2:end-1), 2));
    end
    I = T/(2i*pi);
end
function tmax = vwindow(L, rate, x, onlyE)
    p = max(0, 0.5 - real(x)); if ~onlyE, p = p + 2.5; end
    tmax = (L + 10)/rate + 5;
    for it = 1:8
        tmax = (L + 10 + p*log(max(tmax, 1)))/rate + 5;
    end
end

function y = vnode(v, x0, a, b, z, lmz, onlyE)
%------------------------------------------------------------
% Integrands at the nodes s = x0 + i sinh(v) (v a row vector)
%-------------------------------------------------------------
    s = complex(x0*ones(size(v)), sinh(v));
    w = 1i*cosh(v); base = exp(log_f(s, a, b, lmz)).*w;
    y = seven(base, s, a, b, z, onlyE, w, lmz);
end

function y = seven(base, s, a, b, z, onlyE, w, lmz)
%--------------------------------------------------------------------------
% The seven integrands at the nodes (one row per quantity); near the poles
% of psi(b - a s), psi/Gamma is evaluated by reflection
%--------------------------------------------------------------------------
    if onlyE, y = base; return; end
    x = b - a*s;
    PB = dgamma(x).*base;                          % psi(x) f w
    n = round(real(x)); d = x - n;
    k = real(x) < 0.5 & abs(d) < 0.25;             % nodes close to a pole of psi
    if any(k(:))
        sg = 1 - 2*mod(n(k), 2);                   % (-1)^n
        sx = sg.*sin(pi*d(k)); cx = sg.*cos(pi*d(k));
        sk = s(k); xk = x(k);
        G = exp(-log_sin_pi(sk) - sk*lmz + log_gamma(1 - xk)).*w(k);   % f w / sin(pi x)
        PB(k) = G.*(sx.*dgamma(1 - xk) - pi*cx);
    end
    y = [ base; -(s/z).*base; s.*(s+1)/z^2.*base; s.*PB; -PB;
          -(s/z).*s.*PB; (s/z).*PB ];
end

function [I, nodes, prep] = quad7(a, b, z, gam, s, onlyE)
%--------------------------------------------------------------------------
% MB integral on the parabola s(u) = gam + i u - c u^2 through the saddle:
% trapezoidal rule in a variable v(u) that concentrates the nodes at the
% saddle; the grids of steps h and 2h are compared
%---------------------------------------------------------------------------
    tolq = 1e-15; margin = 6; hv = 1; accept = 1e-7; maxlev = 6;
    P.a = a; P.b = b; P.z = z; P.lmz = logmz(z); P.gam = gam;
    us = imag(s); if abs(us) < 1e-8, us = 1e-8; end
    P.c = max((gam - real(s))/us^2, 1e-6);
    L = -log(tolq); Lm = L + margin; prep = 0;
    g_us = pG(us, P); g0 = pG(0, P); g_m = pG(-us, P); prep = prep + 3;
    thr = max([g_us, g0, g_m]) - (L + 3);
    % peaks: the saddle u*, and -u* if the integrand is not negligible there
    peaks = us;
    if g_m > thr, peaks = [us, -us]; end
    np = numel(peaks); sgv = zeros(1, np); hpk = zeros(1, np);
    for q = 1:np
        g2 = pcurv(peaks(q), P); prep = prep + 3;
        sgv(q) = sqrt(2*Lm/g2)/2; hpk(q) = pi*sqrt(2/(g2*Lm));
    end
    st0 = max(0.5*min(hpk), 0.1);
    pts = peaks; if g0 > thr, pts = [pts, 0]; end
    [lo, n1] = pscan(min(pts), -1, thr, st0, P); [hi, n2] = pscan(max(pts), 1, thr, st0, P);
    prep = prep + n1 + n2;
    Q.K = Lm/(2*pi); Q.c = P.c; Q.up = peaks; Q.sg = sgv; Q.rq = sqrt(2)*sgv;
    Q.np = numel(peaks);
    Q.A = Lm/sqrt(2*pi);            % = sqrt(2 pi) sigma / h_pk, independent of the curvature
    Q.A2 = 0.5*Q.A; Q.cpk = Q.A./(sqrt(2*pi)*Q.sg);
    vlo = qV(lo, Q); vhi = qV(hi, Q);
    nq = 7; if onlyE, nq = 1; end
    n = max(8, ceil((vhi - vlo)/hv)); n = n + mod(n, 2); h = (vhi - vlo)/n;
    if ~isfinite(n) || n > 1e5
        % degenerate contour: the caller uses a vertical line
        I = NaN(nq, 1); nodes = 0; return
    end
    % nodes by Newton from the previous one; integrands all at once
    un = zeros(1, n+1); un(1) = qinv(vlo, lo, Q);
    un(2) = qinv_pred(vlo + h, un(1) + h/qrho(un(1), Q), un(1), Q);
    for j = 3:n+1
        un(j) = qinv_pred(vlo + (j-1)*h, 2*un(j-1) - un(j-2), un(j-1), Q);
    end
    F = pnode(un, P, Q, onlyE);
    nodes = n + 1;
    T = h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,2:end-1), 2));
    for lev = 1:maxlev
        T2 = 2*h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,3:2:end-2), 2));
        if all(abs(T - T2) < accept*max(abs(T), realmin)), break; end
        h = h/2; mu = zeros(1, n);
        for j = 1:n
            mu(j) = qinv_pred(vlo + (2*j-1)*h, 0.5*(un(j) + un(j+1)), un(j), Q);
        end
        Fm = pnode(mu, P, Q, onlyE);
        G = zeros(1, 2*n+1); G(1:2:end) = un; G(2:2:end) = mu; un = G;
        G = zeros(nq, 2*n+1); G(:,1:2:end) = F; G(:,2:2:end) = Fm; F = G;
        nodes = nodes + n; n = 2*n;
        T = h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,2:end-1), 2));
    end
    I = T/(2i*pi);
end

function l = plog(u, P)
    s = complex(P.gam - P.c*u^2, u);
    l = log_f(s, P.a, P.b, P.lmz) + log(complex(-2*P.c*u, 1));
end

function g = pG(u, P)
    s = complex(P.gam - P.c*u^2, u);
    g = real(log_f(s, P.a, P.b, P.lmz)) + log(abs(complex(-2*P.c*u, 1)));
end

function [u, n] = pscan(u0, dirn, thr, st0, P)
    u = u0; st = st0; n = 0;
    for it = 1:40
        n = n + 1;
        if pG(u, P) < thr, return; end
        u = u + dirn*st; st = 1.6*st;
    end
end

function v = qV(u, Q)
    v = Q.K*(asinh(2*u) + 2*Q.c*u);
    for q = 1:Q.np, v = v + Q.A2*erf_own((u - Q.up(q))/Q.rq(q)); end
end

function r = qrho(u, Q)
    if isscalar(u)
        r = Q.K*(2/sqrt(1 + 4*u*u) + 2*Q.c);
        for q = 1:Q.np, r = r + Q.cpk(q)*exp(-((u - Q.up(q))/Q.rq(q))^2); end
        return
    end
    r = Q.K*(2./sqrt(1 + 4*u.^2) + 2*Q.c);
    for q = 1:Q.np
        r = r + Q.cpk(q)*exp(-((u - Q.up(q))/Q.rq(q)).^2);
    end
end

function g2 = pcurv(u0, P)
% |d^2/du^2 log(f(s(u)) s'(u))| at u0 by central differences
    dd = 1e-3*max(1, abs(u0));
    l0 = plog(u0, P); lp = plog(u0 + dd, P); lm = plog(u0 - dd, P);
    d1 = lp - l0; d2 = l0 - lm;
    d1 = d1 - 2i*pi*round(imag(d1)/(2*pi)); d2 = d2 - 2i*pi*round(imag(d2)/(2*pi));
    g2 = max(abs((d1 - d2)/dd^2), 1e-12);
end

function [u, ok] = qinv(vt, u, Q)
    ok = false;
    for it = 1:60
        du = (qV(u, Q) - vt)/qrho(u, Q); u = u - du;
        if abs(du) < 1e-7*max(1, abs(u)), ok = true; return; end
    end
end

function u = qinv_pred(vt, u0, uprev, Q)
    [u, ok] = qinv(vt, u0, Q);
    if ~ok, u = qinv(vt, uprev, Q); end
end

function y = pnode(u, P, Q, onlyE)
%-------------------------------------------------------------------
% integrands at the parabola nodes u (row vector), divided by rho(u)
%--------------------------------------------------------------------
    s = complex(P.gam - P.c*u.^2, u);
    w = complex(-2*P.c*u, ones(size(u)))./qrho(u, Q);
    base = exp(log_f(s, P.a, P.b, P.lmz)).*w;
    y = seven(base, s, P.a, P.b, P.z, onlyE, w, P.lmz);
end

function [I, nodes] = vertical7_sym(a, b, x, x0, onlyE)
%--------------------------------------------------------------------------
% I = (1/pi) int_0^inf Re[f(x0+it) phi_q] dt, t = sinh(v), for z = x < 0
%---------------------------------------------------------------------------
    tolq = 1e-15; margin = 6; accept = 1e-7; maxlev = 6;
    z = complex(x, 0); lmz = logmz(z); L = -log(tolq);
    rate = max(pi - a*pi/2, 1e-3);
    vmax = asinh(vwindow(L, rate, b - a*x0, onlyE)); h0 = 2*pi*asin(0.5)/(L + margin);
    nq = 7; if onlyE, nq = 1; end
    n = ceil(vmax/h0); n = n + mod(n, 2); h = vmax/n;
    F = vsnode((0:n)*h, x0, a, b, z, lmz, onlyE);
    nodes = n + 1;
    T = h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,2:end-1), 2));
    for lev = 1:maxlev
        T2 = 2*h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,3:2:end-2), 2));
        if all(abs(T - T2) < accept*max(abs(T), realmin)), break; end
        h = h/2;
        Fm = vsnode((2*(1:n)-1)*h, x0, a, b, z, lmz, onlyE);
        G = zeros(nq, 2*n+1); G(:,1:2:end) = F; G(:,2:2:end) = Fm; F = G;
        nodes = nodes + n; n = 2*n;
        T = h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,2:end-1), 2));
    end
    I = complex(T/pi, 0);
end

function y = vsnode(v, x0, a, b, z, lmz, onlyE)
%---------------------------------------------------------------------
% real parts of the integrands at s = x0 + i sinh(v) (v a row vector)
%---------------------------------------------------------------------
    s = complex(x0*ones(size(v)), sinh(v));
    w = cosh(v); base = exp(log_f(s, a, b, lmz)).*w;
    y = real(seven(base, s, a, b, z, onlyE, w, lmz));
end

function [I, nodes, prep] = quad7_sym(a, b, x, x0, s, onlyE)
%--------------------------------------------------------------------------
% parabola s(u) = x0 + iu - cu^2 through the conjugate saddles, z = x < 0
% -------------------------------------------------------------------------
    tolq = 1e-15; margin = 6; hv = 1; accept = 1e-7; maxlev = 6;
    z = complex(x, 0);
    P.a = a; P.b = b; P.z = z; P.lmz = logmz(z); P.gam = x0;
    us = abs(imag(s)); if us < 1e-8, us = 1e-8; end
    P.c = max((x0 - real(s))/us^2, 1e-6);
    L = -log(tolq); Lm = L + margin; prep = 0;
    g_us = pG(us, P); g0 = pG(0, P); prep = prep + 2;
    thr = max(g_us, g0) - (L + 3);
    dd = 1e-3*max(1, us);
    l0 = plog(us, P); lp = plog(us + dd, P); lm = plog(us - dd, P); prep = prep + 3;
    d1 = lp - l0; d2 = l0 - lm;                          % unwrap (log f mod 2*pi*i)
    d1 = d1 - 2i*pi*round(imag(d1)/(2*pi)); d2 = d2 - 2i*pi*round(imag(d2)/(2*pi));
    g2 = max(abs((d1 - d2)/dd^2), 1e-12);
    hpk = pi*sqrt(2/(g2*Lm)); sig = sqrt(2*Lm/g2)/2; st0 = max(0.5*hpk, 0.1);
    [hi, n2] = pscan(us, 1, thr, st0, P); prep = prep + n2;
    Q.K = Lm/(2*pi); Q.c = P.c; Q.us = us; Q.sig = sig;
    Q.A = sqrt(2*pi)*sig/hpk; Q.rq = sqrt(2)*sig;
    vhi = qVs(hi, Q);
    nq = 7; if onlyE, nq = 1; end
    n = max(8, ceil(vhi/hv)); n = n + mod(n, 2); h = vhi/n;
    if ~isfinite(n) || n > 1e5
        % degenerate contour: the caller uses a vertical line
        I = NaN(nq, 1); nodes = 0; return
    end
    % nodes by Newton from the previous one; integrands all at once
    un = zeros(1, n+1);
    un(2) = qinvs_pred(h, h/qrhos(0, Q), 0, Q);
    for j = 3:n+1
        un(j) = qinvs_pred((j-1)*h, 2*un(j-1) - un(j-2), un(j-1), Q);
    end
    F = psnode(un, P, Q, onlyE);
    nodes = n + 1;
    T = h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,2:end-1), 2));
    for lev = 1:maxlev
        T2 = 2*h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,3:2:end-2), 2));
        if all(abs(T - T2) < accept*max(abs(T), realmin)), break; end
        h = h/2; mu = zeros(1, n);
        for j = 1:n
            mu(j) = qinvs_pred((2*j-1)*h, 0.5*(un(j) + un(j+1)), un(j), Q);
        end
        Fm = psnode(mu, P, Q, onlyE);
        G = zeros(1, 2*n+1); G(1:2:end) = un; G(2:2:end) = mu; un = G;
        G = zeros(nq, 2*n+1); G(:,1:2:end) = F; G(:,2:2:end) = Fm; F = G;
        nodes = nodes + n; n = 2*n;
        T = h*(0.5*(F(:,1) + F(:,end)) + sum(F(:,2:end-1), 2));
    end
    I = complex(T/pi, 0);
end

function v = qVs(u, Q)
    v = Q.K*(asinh(2*u) + 2*Q.c*u) + 0.5*Q.A*(erf_own((u - Q.us)/Q.rq) + erf_own((u + Q.us)/Q.rq));
end

function r = qrhos(u, Q)
% symmetric node density
    r = Q.K*(2./sqrt(1 + 4*u.^2) + 2*Q.c) + Q.A/(sqrt(2*pi)*Q.sig) ...
        *(exp(-((u - Q.us)/Q.rq).^2) + exp(-((u + Q.us)/Q.rq).^2));
end

function [u, ok] = qinvs(vt, u, Q)
% as qinv, for the symmetric parabola
    ok = false;
    for it = 1:60
        du = (qVs(u, Q) - vt)/qrhos(u, Q); u = u - du;
        if abs(du) < 1e-7*max(1, abs(u)), ok = true; return; end
    end
end

function u = qinvs_pred(vt, u0, uprev, Q)
% as qinv_pred, for the symmetric parabola
    [u, ok] = qinvs(vt, u0, Q);
    if ~ok, u = qinvs(vt, uprev, Q); end
end

function y = psnode(u, P, Q, onlyE)
% imaginary parts of the integrands at the symmetric parabola nodes
    s = complex(P.gam - P.c*u.^2, u);
    w = complex(-2*P.c*u, ones(size(u)))./qrhos(u, Q);
    base = exp(log_f(s, P.a, P.b, P.lmz)).*w;
    y = imag(seven(base, s, P.a, P.b, P.z, onlyE, w, P.lmz));
end

function y = erf_own(x)
% error function: series for |x| <= 1, continued fraction for erfc beyond
    y = zeros(size(x));
    for i = 1:numel(x)
        t = abs(x(i));
        if t <= 1
            s = t; u = t; n = 0;
            while u > 1e-17*s
                n = n + 1; u = u*2*t*t/(2*n + 1); s = s + u;
            end
            v = 2/sqrt(pi)*expmsq(t)*s;
        elseif t < 6
            f = t; C = t; D = 0;
            for k = 1:400
                D = 1/(t + 0.5*k*D); C = t + 0.5*k/C; dl = C*D; f = f*dl;
                if abs(dl - 1) < 1e-16, break; end
            end
            v = 1 - expmsq(t)/(sqrt(pi)*f);
        else
            v = 1;
        end
        y(i) = sign(x(i))*v;
    end
end
function e = expmsq(t)
% exp(-t^2), with t^2 split to avoid its rounding error
    th = round(16*t)/16; e = exp(-th*th)*exp(-(t - th)*(t + th));
end

function g = gammagst(x)
    dwarf = realmin*1000; giant = realmax/1000; machtol = eps;
    k = round(x);
    k1 = k - 1;
    if k == 0, dw = dwarf; else, dw = machtol; end
    if k <= 0 && abs(k - x) <= dw
        if mod(k, 2) ~= 0
            g = sign1(k - x)*giant;
        else
            g = sign1(x - k)*giant;
        end
    elseif x < 0.45
        g = pi/(sin(pi*x)*gammagst(1 - x));
    elseif abs(k - x) < dw && x < 21
        g = 1;
        for n = 2:k1
            g = g*n;
        end
    elseif abs(k - x - 0.5) < dw && x < 21
        g = sqrt(pi);
        for n = 1:k1
            g = g*(n - 0.5);
        end
    elseif x < 3
        if k > x
            k = k1;
        end
        k1b = 3 - k;
        z = k1b + x;
        g = gammagst(z);
        for n = 1:k1b
            g = g/(z - n);
        end
    else
        g = sqrt(2*pi)*exp(-x + (x - 0.5)*log(x) + stirling_large(x));
    end
end

function s = sign1(b)
    if b >= 0, s = 1; else, s = -1; end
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

function s = chepolsum(n, t, ak)
    u0 = 0; u1 = 0; u2 = 0; tt = t + t;
    for k = n:-1:0
        u2 = u1; u1 = u0;
        u0 = tt*u1 - u2 + ak(k+1);
    end
    s = (u0 - u2)/2;
end
