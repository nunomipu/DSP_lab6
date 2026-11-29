w = linspace(-%pi, %pi, 1001);
H = 1 ./ (1 + 0.1 * exp(-%i * w) + 0.2 * exp(-%i * 2 * w));

mag_H = abs(H);
phase_H = atan(imag(H), real(H));

f = scf(0);
clf(f);
f.background = -2;
f.figure_size = [900, 650];

subplot(2, 1, 1);
plot(w, mag_H, "b-", "thickness", 2);
xtitle("Exercise 4: Amplitude Spectrum |H(w)|", "Frequency w (rad/sample)", "|H(w)|");
a = gca();
a.data_bounds = [-%pi, 0.7; %pi, 1.3];
xgrid(1);

subplot(2, 1, 2);
plot(w, phase_H, "r-", "thickness", 2);
xtitle("Exercise 4: Phase Spectrum of H(w)", "Frequency w (rad/sample)", "Phase (rad)");
a = gca();
a.data_bounds = [-%pi, -0.45; %pi, 0.45];
xgrid(1);
