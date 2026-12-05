function [n, info] = ml_count_zeros(alpha, beta, R)
%----------------------------------------------------------------------------
% Computation of the number of zeros of E_{alpha,beta}(z) in |z| < R, by the
%   argument principle.
%----------------------------------------------------------------------------
%   n = ml_count_zeros(alpha, beta, R)
%   [n, info] = ml_count_zeros(alpha, beta, R) also returns
%     info.value        change of arg E along |z| = R, divided by 2*pi
%     info.ok           false if the count is doubtful (a warning is issued)
%
%   It uses no initial values and no iteration, so it checks ml_zeros
%   independently. arg E is followed along the upper half circle
%   (E(conj z) = conj E(z)) with an adaptive step, also bounded where the
%   exponential term makes the phase change quickly (small alpha).
%   Choose R away from the zeros, e.g. halfway between two consecutive ones.
%   The cost grows like r = R^(1/alpha); a warning is issued if r > 550, the
%   range in which ml_mb has been validated.
%
%   Example:
%     [zc, zr] = ml_zeros(1.5, 1.2, 16);
%     R = (abs(zc(1)) + abs(zc(2)))/2;
%     n = ml_count_zeros(1.5, 1.2, R)    % 31 = 2*nnz(abs(zc) < R) + nnz(abs(zr) < R)
%-------------------------------------------------------------------------------------
%  AUTHORS: Amparo Gil, Thorsten Neuschel, Javier Segura and Nico M. Temme
%-------------------------------------------------------------------------------------
    if ~(isscalar(R) && imag(R) == 0 && real(R) > 0 && isfinite(R))
        error('ml_count_zeros:input', 'R must be a positive number');
    end
    R = real(R);
    r = R^(1/alpha);
    if r > 550
        warning('ml_count_zeros:range', 'r = R^(1/alpha) = %.0f > 550: beyond the validated range of ml_mb', r);
    end
    thx = min(pi, alpha*acos(max(-1, -40/r)));  % exponential term not negligible
    dcap = (pi/8)*alpha/r;                       % phase step <= pi/8 there
    th = 0; d = min(pi/400, dcap); dmin = 1e-10;
    E0 = evalE(alpha, beta, R);
    W = 0; ok = true;
    if E0 == 0, ok = false; end
    while th < pi - 1e-15
        d = min(d, pi - th);
        if th < thx, d = min(d, dcap); end
        E1 = evalE(alpha, beta, R*exp(1i*(th + d)));
        dA = angle(E1/E0);
        if abs(dA) > pi/4 && d > dmin
            d = d/2;                      % arg E changes too fast: smaller step
            continue
        end
        if abs(dA) > pi/4, ok = false; end  % a zero very close to the circle
        W = W + dA; th = th + d; E0 = E1;
        if abs(dA) < pi/16, d = min(1.5*d, pi/32); end
    end
    value = W/pi;                         % = 2*W/(2*pi): both half circles
    n = round(value);
    if abs(value - n) > 0.05, ok = false; end
    info = struct('value', value, 'ok', ok);
    if ~ok
        warning('ml_count_zeros:doubtful', ...
            'Doubtful count (value %.4f): a zero may lie very close to |z| = %g; try another R.', value, R);
    end
end

function e = evalE(alpha, beta, z)
    r = ml_mb(alpha, beta, z, 'E'); e = r.E;
end
