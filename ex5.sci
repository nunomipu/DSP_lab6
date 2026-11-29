w = linspace(-%pi, %pi, 1001);
H = 1 + exp(-%i * w);
X = 1 ./ (1 - 0.5 * exp(-%i * w));
Y = H .* X;

mag_Y = abs(Y);
reY = real(Y);
imY = imag(Y);
reY(abs(reY) < 1e-12) = 0;
imY(abs(imY) < 1e-12) = 0;
phase_Y = atan(imY, reY);
phase_Y(mag_Y < 1e-12) = 0;

f = scf(0);
clf(f);
f.background = -2;
f.figure_size = [900, 650];

subplot(2, 1, 1);
plot(w, mag_Y, "b-", "thickness", 2);
xtitle("Exercise 5: Amplitude Spectrum |Y(w)|", "Frequency w (rad/sample)", "|Y(w)|");
a = gca();
a.data_bounds = [-%pi, -0.2; %pi, 4.3];
xgrid(1);

subplot(2, 1, 2);
plot(w, phase_Y, "r-", "thickness", 2);
xtitle("Exercise 5: Phase Spectrum of Y(w)", "Frequency w (rad/sample)", "Phase (rad)");
a = gca();
a.data_bounds = [-%pi, -1.8; %pi, 1.8];
xgrid(1);
