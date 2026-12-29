function [amp, phase, c] = piecewise_fourier(theta_e, jump, n)
%PIECEWISE_FOURIER  Exact Fourier coefficients of a piecewise-constant
%periodic waveform from its jump angles.
%
%   [amp, phase, c] = piecewise_fourier(theta_e, jump, n)
%
%   theta_e  angles [rad] where the waveform jumps;  jump  size of each jump
%   n        harmonic orders (positive integers)
%   amp      amplitude of each harmonic, phase its phase (sine reference),
%            c the complex coefficient c_n of  v = sum c_n exp(i n theta).
%
%   Integrating by parts, the derivative of the waveform is a train of
%   impulses, so c_n = sum_k jump_k exp(-i n theta_k) / (i 2 pi n), exactly -
%   no sampling, no leakage, no aliasing. amp = 2|c_n|; the harmonic is
%   amp*sin(n theta + phase).

    n = n(:);
    c = (exp(-1i * n * theta_e(:).') * jump(:)) ./ (1i * 2 * pi * n);
    amp = 2 * abs(c);
    phase = angle(1i * 2 * c);                         % v_n = amp sin(n th + phase)
end
