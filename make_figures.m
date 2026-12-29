function make_figures()
%MAKE_FIGURES  Recreate every figure and number in README.md.
%   Plots are saved in figures/. No toolboxes, no Simulink.
    close all;
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    N = 3; mf = 15; ma = 0.9; pf = 0.9;          % 7-level CHB, 900 Hz carrier at 60 Hz
    schemes = {'PS', 'IPD', 'APOD', 'POD'};
    sc = {palette('blue'), palette('red'), palette('green'), palette('purple')};

    %% Figure 1 - waveforms: phase-shifted vs in-phase level-shifted -----------
    fig = figure('Visible', 'off', 'Color', 'w');
    show = {'PS', 'IPD'};
    titles = {'Phase-shifted carriers (PS)', 'Level-shifted, in phase (IPD)'};
    for c = 1:2
        r = chb_analyze(N, ma, mf, show{c}, pf);
        subplot(2, 2, c); hold on;
        for k = 1:N
            [th, v] = wave_sample(r.phase_a.cell(k), 6000);
            plot(th * 180/pi, v + 3 * (N - k), '-', 'Color', sc{c}, 'LineWidth', 1);
            text(365, 3 * (N - k), sprintf('cell %d', k), 'FontSize', 8);
        end
        xlim([0 360]); ylim([-1.5 7.5]); set(gca, 'XTick', 0:90:360, 'YTick', []);
        grid on; box on; title(titles{c});
        subplot(2, 2, 2 + c); hold on;
        [th, va] = wave_sample(r.phase_a.phase, 6000);
        [~, vl] = wave_sample(r.line_ab, 6000);
        plot(th * 180/pi, vl, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
        plot(th * 180/pi, va, '-', 'Color', sc{c}, 'LineWidth', 1.2);
        xlim([0 360]); ylim([-6.2 6.2]); set(gca, 'XTick', 0:90:360);
        grid on; box on; xlabel('angle [deg]'); ylabel('voltage [p.u. of cell DC]');
        legend({'line-to-line v_{ab}', 'phase v_{aN} (7 levels)'}, 'Location', 'southoutside', 'FontSize', 8);
    end
    save_png(fig, fullfile(out_dir, 'fig1_waveforms.png'), 1100, 820);

    %% Figure 2 - exact line-voltage spectra, log scale -------------------------
    n_max = 200;
    res = cell(1, 4);
    fprintf('\n7-level CHB, ma = %.2f, carrier ratio mf = %d, load pf = %.1f (voltages per unit of cell DC):\n', ma, mf, pf);
    fprintf('  %-5s %8s %9s %9s %9s %9s %18s %14s\n', 'scheme', 'V1 line', 'THD line', 'WTHD', 'V5/V1', 'V7/V1', 'cell power share', 'transitions');
    for s = 1:4
        res{s} = chb_analyze(N, ma, mf, schemes{s}, pf, 1000);   % WTHD over n <= 1000
        r = res{s};
        fprintf('  %-5s %8.4f %8.2f%% %8.3f%% %8.3f%% %8.3f%%   %s   %s\n', schemes{s}, r.V1_line, 100*r.thd_line, ...
                100*r.wthd_line, 100*r.amp_line(5)/r.V1_line, 100*r.amp_line(7)/r.V1_line, ...
                mat2str(round(1000*r.power_share)/1000), mat2str(r.edges_per_cell));
    end
    fprintf('  theory: V1 line = sqrt(3)*ma*N = %.4f\n', sqrt(3) * ma * N);
    first = find(res{1}.amp_line(2:end) / res{1}.V1_line > 1e-6, 1) + 1;
    fprintf('  PS: largest line harmonic below n = %d is %.1e of V1; first harmonic above 1e-6 is n = %d (2*N*mf = %d)\n', ...
            first, max(res{1}.amp_line(2:first-1)) / res{1}.V1_line, first, 2*N*mf);

    fig = figure('Visible', 'off', 'Color', 'w');
    for s = 1:4
        subplot(4, 1, s);
        a = res{s}.amp_line(1:n_max).' / res{s}.V1_line;
        n = 1:n_max;
        for k = 2:n_max
            if a(k) > 1e-6
                semilogy([n(k) n(k)], [1e-6 a(k)], '-', 'Color', sc{s}, 'LineWidth', 1.5); hold on;
            end
        end
        semilogy(1, 1, 'ko', 'MarkerFaceColor', 'k'); hold on;
        set(gca, 'YScale', 'log');
        xlim([0 n_max]); ylim([1e-6 1.5]); grid on; box on;
        set(gca, 'YTick', [1e-6 1e-4 1e-2 1]);
        ylabel('V_n / V_1');
        text(n_max * 0.99, 0.3, sprintf('%s:  THD %.1f %%,  WTHD %.2f %%', schemes{s}, 100*res{s}.thd_line, 100*res{s}.wthd_line), ...
             'HorizontalAlignment', 'right', 'FontSize', 9, 'BackgroundColor', 'w');
        if s == 1
            title(sprintf('Line-to-line voltage spectra, exact (ma = %.1f, mf = %d): nothing below 10^{-6} is drawn', ma, mf));
        end
    end
    xlabel('harmonic order n');
    save_png(fig, fullfile(out_dir, 'fig2_line_spectra.png'), 1000, 900);

    %% Figure 3 - sweeps over the modulation index ----------------------------
    mas = 0.05:0.05:0.95;
    mf_eq = 93;                                       % level-shifted ratio with ~equal transitions
    V1 = zeros(4, numel(mas)); THD = V1; WTHD = V1;
    WTHD_eq = zeros(1, numel(mas)); THD_eq = WTHD_eq;
    for k = 1:numel(mas)
        for s = 1:4
            r = chb_analyze(N, mas(k), mf, schemes{s}, pf, 1000);
            V1(s, k) = r.V1_phase; THD(s, k) = r.thd_line; WTHD(s, k) = r.wthd_line;
        end
        r = chb_analyze(N, mas(k), mf_eq, 'IPD', pf, 1000);
        THD_eq(k) = r.thd_line; WTHD_eq(k) = r.wthd_line;
    end
    n_ps = sum(res{1}.edges_per_cell);
    r = chb_analyze(N, 0.9, mf_eq, 'IPD'); n_eq = sum(r.edges_per_cell);
    fprintf('\nSwitching transitions per phase per cycle: PS (mf = %d) %d, IPD (mf = %d) %d, IPD (mf = %d) %d\n', ...
            mf, n_ps, mf, sum(res{2}.edges_per_cell), mf_eq, n_eq);
    fprintf('  max |V1/(N ma) - 1| over ma = 0.05..0.95: PS %.1e, IPD %.1e, APOD %.1e, POD %.1e\n', ...
            max(abs(V1 ./ (N * mas) - 1), [], 2));
    k9 = find(abs(mas - 0.9) < 1e-9);
    fprintf('  WTHD at ma = 0.9: PS(mf=%d) %.3f %%, IPD(mf=%d) %.3f %%, IPD(mf=%d, equal transitions) %.3f %%\n', ...
            mf, 100*WTHD(1, k9), mf, 100*WTHD(2, k9), mf_eq, 100*WTHD_eq(k9));

    fig = figure('Visible', 'off', 'Color', 'w');
    subplot(1, 3, 1); hold on;
    plot([0 1], [0 1], 'k-', 'LineWidth', 3, 'Color', [0.8 0.8 0.8]);
    mk = {'o', 's', 'd', 'x'}; ms = [9 7 5 6];
    for s = 1:4
        plot(mas, V1(s, :) / N, mk{s}, 'Color', sc{s}, 'MarkerSize', ms(s), 'LineWidth', 1.2);
    end
    grid on; box on; axis([0 1 0 1]);
    xlabel('modulation index m_a'); ylabel('V_1 / (N E)');
    legend([{'theory: m_a'}, schemes], 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8);
    title('(a) Fundamental is linear');
    subplot(1, 3, 2); hold on;
    for s = 1:4
        plot(mas, 100 * THD(s, :), '-', 'Color', sc{s}, 'LineWidth', 1.6);
    end
    grid on; box on; xlim([0 1]); ylim([0 100]);
    xlabel('m_a'); ylabel('line THD [%] (exact, all harmonics)');
    legend(schemes, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8);
    title(sprintf('(b) THD, same carrier (mf = %d)', mf));
    subplot(1, 3, 3);
    semilogy(mas, 100 * WTHD(1, :), '-', 'Color', sc{1}, 'LineWidth', 1.6); hold on;
    semilogy(mas, 100 * WTHD(2, :), '-', 'Color', sc{2}, 'LineWidth', 1.6);
    semilogy(mas, 100 * WTHD_eq, '--', 'Color', sc{2}, 'LineWidth', 1.6);
    grid on; box on; xlim([0 1]); ylim([0.01 10]);
    xlabel('m_a'); ylabel('line WTHD [%]');
    legend({sprintf('PS, mf = %d (%d transitions)', mf, n_ps), ...
            sprintf('IPD, mf = %d (%d)', mf, sum(res{2}.edges_per_cell)), ...
            sprintf('IPD, mf = %d (%d)', mf_eq, n_eq)}, 'Location', 'southoutside', 'FontSize', 8);
    title('(c) WTHD, fair switching budget');
    save_png(fig, fullfile(out_dir, 'fig3_modulation_sweeps.png'), 1300, 620);

    %% Figure 4 - why not a sampled FFT? ---------------------------------------
    r = res{1};
    w = r.line_ab;
    n_chk = [1 83 89 91 97 175 181];
    amp_ex = piecewise_fourier(w.theta, w.jump, n_chk);
    spp = 2 .^ (8:2:20);                                % samples per fundamental period
    err = zeros(size(spp));
    for k = 1:numel(spp)
        [~, v] = wave_sample(w, spp(k));
        X = fft(v) / spp(k);
        a_fft = 2 * abs(X(n_chk + 1));
        err(k) = max(abs(a_fft(:) - amp_ex(:))) / r.V1_line;
    end
    fprintf('\nSampled-FFT error vs exact, line voltage, harmonics %s:\n', mat2str(n_chk));
    for k = 1:numel(spp)
        fprintf('  %7d samples/period (%.2f us at 60 Hz): max error %.2e of V1\n', spp(k), 1e6/(60*spp(k)), err(k));
    end
    fprintf('  THD with harmonics up to n = 50 / 200 / 1000 / exact: %.2f / %.2f / %.2f / %.2f %%\n', ...
            100 * sqrt(sum(r.amp_line(2:50) .^ 2)) / r.V1_line, 100 * sqrt(sum(r.amp_line(2:200) .^ 2)) / r.V1_line, ...
            100 * sqrt(sum(piecewise_fourier(w.theta, w.jump, 2:1000) .^ 2)) / r.V1_line, 100 * r.thd_line);

    fig = figure('Visible', 'off', 'Color', 'w');
    loglog(spp, err, 'o-', 'Color', palette('blue'), 'LineWidth', 1.8, 'MarkerFaceColor', palette('blue')); hold on;
    loglog(spp, err(1) * spp(1) ./ spp, 'k--', 'LineWidth', 1.2);
    plot([1e6/60 1e6/60], [1e-8 1], ':', 'Color', palette('grey'), 'LineWidth', 1.2);
    text(1e6/60 * 1.1, 3e-2, '1 \mus step at 60 Hz', 'FontSize', 9);
    grid on; box on; ylim([1e-7 1]);
    xlabel('samples per fundamental period'); ylabel('max |FFT - exact| / V_1');
    legend({'sampled FFT error', 'slope -1 (edge quantisation)'}, 'Location', 'southwest');
    title('A sampled FFT converges only as 1/N; the edge-based series is exact');
    save_png(fig, fullfile(out_dir, 'fig4_fft_vs_exact.png'), 900, 520);
    fprintf('\n');
end

function [theta, v] = wave_sample(w, n_points)
%WAVE_SAMPLE  Sample a piecewise-constant waveform on a uniform grid
%(as a fixed-step simulation would), for plots and FFT comparisons.
    theta = (0:n_points - 1) * (2*pi / n_points);
    v = w.v0 + zeros(size(theta));
    for k = 1:numel(w.theta)
        v(theta >= w.theta(k)) = v(theta >= w.theta(k)) + w.jump(k);
    end
end

function c = palette(name)
%PALETTE  Consistent colours for all figures in this repo.
    switch lower(name)
        case 'blue',   c = [0.000 0.447 0.741];
        case 'orange', c = [0.850 0.325 0.098];
        case 'green',  c = [0.466 0.674 0.188];
        case 'purple', c = [0.494 0.184 0.556];
        case 'red',    c = [0.800 0.100 0.150];
        case 'grey',   c = [0.450 0.450 0.450];
        case 'black',  c = [0.000 0.000 0.000];
        otherwise,     error('palette:name', 'Unknown colour "%s".', name);
    end
end

function save_png(fig, file, width_px, height_px)
%SAVE_PNG  Save a figure as a PNG at a fixed pixel size.
%   Forces the light theme first: MATLAB R2025a+ follows the desktop theme,
%   which would otherwise export dark figures with grey text.
    if isprop(fig, 'Theme')
        set(fig, 'Theme', 'light');
    end
    dpi = 150;
    set(fig, 'Units', 'pixels', 'Position', [50 50 width_px height_px]);
    set(fig, 'PaperUnits', 'inches', ...
             'PaperPosition', [0 0 width_px/dpi height_px/dpi], ...
             'PaperSize', [width_px/dpi height_px/dpi]);
    print(fig, file, '-dpng', sprintf('-r%d', dpi));
    fprintf('  saved %s\n', file);
end
