function r = chb_analyze(N, ma, mf, scheme, pf, n_max)
%CHB_ANALYZE  Three-phase CHB with one modulation scheme: spectra, THD,
%cell power sharing and switching counts, all from exact switching angles.
%
%   r = chb_analyze(N, ma, mf, scheme)
%   r = chb_analyze(N, ma, mf, scheme, pf, n_max)
%
%   pf     load displacement power factor (lagging), default 0.9
%   n_max  highest harmonic reported (default 200)
%
%   r.V1_phase, r.V1_line    fundamental amplitudes (per unit of the cell DC voltage)
%   r.amp_phase, r.amp_line  harmonic amplitudes, n = 1..n_max
%   r.thd_line, r.thd_phase  exact THD (from exact RMS, i.e. ALL harmonics)
%   r.wthd_line              weighted THD  sqrt(sum (V_n/n)^2)/V_1, n = 2..n_max
%   r.power_share            1 x N share of real power delivered by each cell
%   r.edges_per_cell         switching transitions per cell per cycle
%   r.phase_a, r.line_ab     the waveforms themselves (r.phase_a.cell(k) per cell)
%
%   A waveform is a struct: value v0 at angle 0, then a step of jump(i) at
%   angle theta(i). Everything below works on those exact switching angles.

    if nargin < 5 || isempty(pf), pf = 0.9; end
    if nargin < 6 || isempty(n_max), n_max = 200; end
    a = chb_modulate(N, ma, mf, scheme, 0);
    b = chb_modulate(N, ma, mf, scheme, -2*pi/3);
    vab = wave_sum([a.phase, b.phase], [1 -1]);
    n = 1:n_max;

    [r.amp_phase, ph_phase] = piecewise_fourier(a.phase.theta, a.phase.jump, n);
    r.amp_line = piecewise_fourier(vab.theta, vab.jump, n);
    r.V1_phase = r.amp_phase(1);
    r.V1_line = r.amp_line(1);
    r.thd_phase = sqrt(max(wave_rms(a.phase)^2 - r.V1_phase^2/2, 0)) / (r.V1_phase / sqrt(2));
    r.thd_line  = sqrt(max(wave_rms(vab)^2 - r.V1_line^2/2, 0)) / (r.V1_line / sqrt(2));
    r.wthd_line = sqrt(sum((r.amp_line(2:end) ./ n(2:end).') .^ 2)) / r.V1_line;

    % Real power of each cell: its fundamental voltage times the phase
    % current, which lags the phase-voltage fundamental by acos(pf).
    phi_i = ph_phase(1) - acos(pf);
    P = zeros(1, N);
    for k = 1:N
        [Ak, phk] = piecewise_fourier(a.cell(k).theta, a.cell(k).jump, 1);
        P(k) = Ak * cos(phk - phi_i);
    end
    r.power_share = P / sum(P);
    r.edges_per_cell = a.n_edges;
    r.phase_a = a; r.line_ab = vab;
end

function out = chb_modulate(N, ma, mf, scheme, shift, E)
%CHB_MODULATE  Exact switching pattern of one phase of an N-cell cascaded
%H-bridge (CHB) inverter: 2N+1 voltage levels.
%
%   out = chb_modulate(N, ma, mf, scheme)
%   out = chb_modulate(N, ma, mf, scheme, shift, E)
%
%   N       H-bridge cells per phase (N = 3 -> 7 levels)
%   ma      amplitude modulation index (linear range 0 < ma <= 1)
%   mf      carrier/fundamental frequency ratio (integer, so one fundamental
%           period contains whole carrier periods)
%   scheme  'PS'   phase-shifted carriers: every cell uses unipolar PWM on a
%                  full-range carrier; cell k's carrier is delayed by
%                  (k-1)*180/N carrier-degrees
%           'IPD'  level-shifted, all 2N carriers in phase
%           'APOD' level-shifted, adjacent carriers in opposition
%           'POD'  level-shifted, positive band in opposition to negative band
%   shift   reference phase [rad] (0 for phase a, -2*pi/3 for b, ...)
%   E       DC voltage per cell (default 1 -> per unit)
%
%   out.cell(k)  waveform of cell k     (struct: theta, jump, v0)
%   out.phase    phase voltage = sum of cells
%   out.n_edges  switching transitions per cell per fundamental period
%   A waveform is piecewise constant: value v0 on [0, theta(1)), and it
%   steps by jump(i) at theta(i).

    if nargin < 5 || isempty(shift), shift = 0; end
    if nargin < 6 || isempty(E), E = 1; end
    if abs(mf - round(mf)) > 1e-12
        error('chb_modulate:mf', 'mf must be an integer.');
    end
    ref = @(th) ma * sin(th + shift);
    out.cell = repmat(struct('theta', [], 'jump', [], 'v0', 0), 1, N);
    out.n_edges = zeros(1, N);

    switch upper(scheme)
        case 'PS'
            for k = 1:N
                psi = (k - 1) * (pi / N) / mf;        % carrier shift in fundamental radians
                car = @(th) triangle_carrier(th, mf, psi, -1, 1);
                [ta, ra, sa] = pwm_edges(ref, car);                % leg A: ref vs carrier
                [tb, rb, sb] = pwm_edges(@(th) -ref(th), car);     % leg B: -ref vs carrier
                v0 = E * (sa - sb);
                out.cell(k) = make_wave([ta tb], E * [ra, -rb], v0);
                out.n_edges(k) = numel(ta) + numel(tb);
            end
        case {'IPD', 'APOD', 'POD'}
            dth = pi / mf;                            % half a carrier period
            for k = 1:N
                lo = (k - 1) / N; hi = k / N;         % positive band of cell k
                [sp, sn] = ls_shifts(upper(scheme), k, dth);
                carP = @(th) triangle_carrier(th, mf, sp, lo, hi);
                carN = @(th) triangle_carrier(th, mf, sn, -hi, -lo);
                [tp, rp, s_p] = pwm_edges(ref, carP);
                [tn, rn, s_n] = pwm_edges(ref, carN);
                % cell = E*([ref > carP] - [ref < carN]) = E*([ref > carP] + [ref > carN] - 1)
                v0 = E * (s_p + s_n - 1);
                out.cell(k) = make_wave([tp tn], E * [rp rn], v0);
                out.n_edges(k) = numel(tp) + numel(tn);
            end
        otherwise
            error('chb_modulate:scheme', 'Unknown scheme "%s".', scheme);
    end
    out.phase = wave_sum(out.cell);
end

function [sp, sn] = ls_shifts(scheme, k, dth)
% Carrier phase shifts for the level-shifted schemes. Band index from the
% bottom: negative bands 1..N, positive bands N+1..2N.
    switch scheme
        case 'IPD',  sp = 0;                sn = 0;
        case 'POD',  sp = 0;                sn = dth;
        case 'APOD', sp = mod(k - 1, 2) * dth;   sn = mod(k, 2) * dth;
    end
end

function w = make_wave(theta, jump, v0)
    [theta, order] = sort(theta);
    w = struct('theta', theta, 'jump', jump(order), 'v0', v0);
end

function [theta_e, rise, s0] = pwm_edges(ref, car, n_grid)
%PWM_EDGES  Exact switching angles of a comparator  s(theta) = [ref > car].
%
%   [theta_e, rise] = pwm_edges(ref, car)
%   [theta_e, rise, s0] = pwm_edges(ref, car, n_grid)
%
%   ref, car  function handles of theta (vectorised), both 2*pi periodic.
%   theta_e   sorted switching angles in [0, 2*pi)
%   rise      +1 where s steps 0 -> 1, -1 where it steps 1 -> 0
%   s0        comparator state on [0, theta_e(1))
%
%   Natural sampling: every crossing of ref(theta) = car(theta) is
%   bracketed on a fine periodic grid (default 2^15 points per period) and
%   refined by bisection to ~1e-15 rad, so the PWM waveform is known to
%   machine precision and its Fourier series can be computed exactly
%   (see PIECEWISE_FOURIER) instead of from a sampled FFT.
%
%   The grid is offset from 0 by an irrational fraction of a grid step and
%   treated cyclically. Carriers often touch the reference exactly at
%   theta = 0 (e.g. both are zero there); an offset grid never evaluates
%   that degenerate point, and the cyclic treatment guarantees an even
%   number of edges whose rises and falls alternate.

    if nargin < 3, n_grid = 2^15; end
    dth = 2*pi / n_grid;
    th0 = dth / pi;                                   % irrational offset
    th = th0 + (0:n_grid - 1) * dth;
    s = (ref(th) - car(th)) > 0;
    s_next = s([2:end, 1]);                           % cyclic neighbour
    idx = find(s ~= s_next);
    f = @(x) ref(x) - car(x);
    theta_e = zeros(1, numel(idx));
    rise = zeros(1, numel(idx));
    for k = 1:numel(idx)
        a = th(idx(k)); b = a + dth;                  % last bracket ends at th0 + 2*pi
        sa = s(idx(k));
        for it = 1:60                                 % bisection
            m = 0.5 * (a + b);
            if (f(m) > 0) == sa
                a = m;
            else
                b = m;
            end
            if b - a < 1e-15, break, end
        end
        theta_e(k) = 0.5 * (a + b);
        rise(k) = 2 * s_next(idx(k)) - 1;
    end
    theta_e = mod(theta_e, 2*pi);
    [theta_e, order] = sort(theta_e);
    rise = rise(order);
    % State at theta = 0+: undo the edges that lie in [0, th0)
    s0 = double(s(1)) - sum(rise(theta_e < th0));
end

function c = triangle_carrier(theta, mf, shift, lo, hi)
%TRIANGLE_CARRIER  Triangular carrier evaluated exactly at any angle.
%
%   c = triangle_carrier(theta, mf, shift, lo, hi)
%
%   theta  fundamental angle [rad] (any size)
%   mf     carrier periods per fundamental period (frequency ratio)
%   shift  carrier phase shift, in fundamental radians
%   lo,hi  carrier range; the carrier is at lo when mf*(theta-shift)/(2 pi)
%          is an integer and at hi half a carrier period later.

    u = mod(mf * (theta - shift) / (2*pi), 1);         % position in carrier period
    c = lo + (hi - lo) * (1 - abs(2 * u - 1));
end

function w = wave_sum(waves, signs)
%WAVE_SUM  Sum (or difference) of piecewise-constant waveforms.
%
%   w = wave_sum(waves)            % sum of a struct array of waveforms
%   w = wave_sum(waves, signs)     % weighted, e.g. [1 -1] for v_a - v_b

    if nargin < 2, signs = ones(1, numel(waves)); end
    th = []; jp = []; v0 = 0;
    for k = 1:numel(waves)
        th = [th, waves(k).theta]; %#ok<AGROW>
        jp = [jp, signs(k) * waves(k).jump]; %#ok<AGROW>
        v0 = v0 + signs(k) * waves(k).v0;
    end
    [th, order] = sort(th);
    w = struct('theta', th, 'jump', jp(order), 'v0', v0);
end

function r = wave_rms(w)
%WAVE_RMS  Exact RMS of a piecewise-constant periodic waveform (period 2*pi).
    lv = w.v0 + [0, cumsum(w.jump)];                 % level on each interval
    edges = [0, w.theta, 2*pi];
    r = sqrt(sum(lv .^ 2 .* diff(edges)) / (2*pi));
end
