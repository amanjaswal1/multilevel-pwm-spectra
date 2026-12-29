function run_tests()
%RUN_TESTS  Run all checks:  >> run_tests
    tests = {@test_fourier_square_wave, ...
             @test_edges_consistent, ...
             @test_ps_exact_baseband, ...
             @test_independent_fft, ...
             @test_line_and_sharing};
    n_fail = 0;
    for i = 1:numel(tests)
        name = func2str(tests{i});
        try
            tests{i}();
            fprintf('PASS  %s\n', name);
        catch err
            n_fail = n_fail + 1;
            fprintf('FAIL  %s: %s\n', name, err.message);
        end
    end
    fprintf('%d passed, %d failed\n', numel(tests) - n_fail, n_fail);
    if n_fail > 0, error('run_tests:failed', '%d test(s) failed.', n_fail); end
end

function test_fourier_square_wave()
% A +-1 square wave (jumps +2 at 0, -2 at pi) has b_n = 4/(n pi) for odd n
% and 0 for even n.
    w = struct('theta', [0 pi], 'jump', [2 -2]);
    n = 1:15;
    amp = piecewise_fourier(w.theta, w.jump, n);
    expect = zeros(size(n)); expect(1:2:end) = 4 ./ (pi * n(1:2:end));
    assert(max(abs(amp(:).' - expect)) < 1e-14, 'square-wave coefficients');
end

function test_edges_consistent()
% Every comparator gives an even number of edges with alternating
% direction; every cell waveform is periodic (jumps sum to zero) and stays
% within its levels -E..E.
    for sch = {'PS', 'IPD', 'APOD', 'POD'}
        for mf = [9 15 30]
            r = chb_analyze(3, 0.85, mf, sch{1});
            for k = 1:3
                w = r.phase_a.cell(k);
                assert(abs(sum(w.jump)) < 1e-12, sprintf('%s mf=%d cell %d not periodic', sch{1}, mf, k));
                lv = w.v0 + [0 cumsum(w.jump)];
                assert(all(ismember(round(lv), [-1 0 1])) && max(abs(lv - round(lv))) < 1e-12, ...
                       sprintf('%s mf=%d cell %d has invalid levels', sch{1}, mf, k));
            end
        end
    end
end

function test_ps_exact_baseband()
% Phase-shifted PWM with natural sampling: the fundamental equals ma*N*E
% exactly and every harmonic below the first carrier group (2*N*mf) minus
% its sideband reach is zero to machine precision. (At exactly ma = 1 the
% reference touches the carrier peaks - a degenerate tangency - so the
% test stays just inside the linear range.)
    N = 3; mf = 15;
    for ma = [0.3 0.7 0.99]
        r = chb_analyze(N, ma, mf, 'PS');
        amp = r.amp_phase;
        assert(abs(amp(1) - ma * N) < 1e-12, sprintf('ma=%.1f: V1 = %.15f', ma, amp(1)));
        assert(max(amp(2:60)) < 1e-10, sprintf('ma=%.1f: baseband harmonic %.2e', ma, max(amp(2:60))));
    end
end

function test_independent_fft()
% Cross-check the exact edge-based spectrum against a brute-force method
% that shares no code with it: evaluate the comparators directly on a very
% fine grid and take an FFT. Includes the low-order harmonics that
% level-shifted PWM produces at a low odd carrier ratio.
    N = 3; ma = 0.9; mf = 15;
    Ns = 2^20; th = (0:Ns - 1) * 2*pi/Ns + pi/Ns;
    ref = ma * sin(th);
    tri = 1 - abs(2 * mod(mf * th / (2*pi), 1) - 1);       % carrier, 0 to 1
    v = zeros(size(th));
    for k = 1:N
        cP = (k - 1 + tri) / N;
        cN = (-k + tri) / N;
        v = v + (ref > cP) - (ref < cN);
    end
    X = fft(v) / Ns;
    amp_fft = 2 * abs(X(2:51));
    r = chb_analyze(N, ma, mf, 'IPD');
    amp = r.amp_phase(1:50);
    assert(max(abs(amp(:).' - amp_fft)) < 2e-4, sprintf('max difference %.2e', max(abs(amp(:).' - amp_fft))));
    assert(amp(5) > 0.03 && amp(7) > 0.06, 'expected low-order 5th/7th harmonics for IPD at mf = 15');
end

function test_line_and_sharing()
% Line-to-line voltage has no triplen harmonics and a fundamental sqrt(3)
% times the phase value; PS-PWM shares power equally between cells while
% level-shifted PWM does not; a harmonic sum truncated at n = 4000 approaches
% the exact-RMS THD from below (the PWM tail decays slowly, ~1/n).
    r = chb_analyze(3, 0.9, 15, 'PS', 0.9, 4000);
    trip = 3:3:4000;
    assert(max(r.amp_line(trip)) < 1e-10, 'triplen harmonics in line voltage');
    assert(abs(r.V1_line / r.V1_phase - sqrt(3)) < 1e-12, 'line/phase fundamental ratio');
    assert(max(abs(r.power_share - 1/3)) < 1e-9, 'PS power sharing should be equal');
    thd_sum = sqrt(sum(r.amp_line(2:end) .^ 2)) / r.V1_line;
    assert(thd_sum < r.thd_line && thd_sum / r.thd_line > 0.99, sprintf('THD exact %.5f vs sum %.5f', r.thd_line, thd_sum));
    s = chb_analyze(3, 0.9, 15, 'IPD');
    assert(min(s.power_share) < 0.2 && max(s.power_share) > 0.4, 'IPD sharing should be unequal');
end
