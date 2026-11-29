w = linspace(-%pi, %pi, 1001);

// Part (a): x1(n) = 0.1^n * u(n) => X1(w) = 1 / (1 - 0.1*e^{-jw})
X1 = 1 ./ (1 - 0.1 * exp(-%i * w));
mag_X1 = abs(X1);
phase_X1 = atan(imag(X1), real(X1));

f0 = scf(0);
clf(f0);
f0.background = -2;
f0.figure_size = [900, 650];

subplot(2, 1, 1);
plot(w, mag_X1, "b-", "thickness", 2);
xtitle("Exercise 3a: Amplitude Spectrum of x1(n) = 0.1^n u(n)", "Frequency w (rad/sample)", "|X1(w)|");
a = gca();
a.data_bounds = [-%pi, 0.85; %pi, 1.15];
xgrid(1);

subplot(2, 1, 2);
plot(w, phase_X1, "r-", "thickness", 2);
xtitle("Exercise 3a: Phase Spectrum of x1(n) = 0.1^n u(n)", "Frequency w (rad/sample)", "Phase (rad)");
a = gca();
a.data_bounds = [-%pi, -0.15; %pi, 0.15];
xgrid(1);


// Part (b): x2(n) = delta(n) + delta(n-1) + delta(n-2) + delta(n-3)
//           X2(w) = 1 + e^{-jw} + e^{-j2w} + e^{-j3w}
X2 = 1 + exp(-%i * w) + exp(-%i * 2 * w) + exp(-%i * 3 * w);
mag_X2 = abs(X2);
re2 = real(X2);
im2 = imag(X2);
re2(abs(re2) < 1e-12) = 0;
im2(abs(im2) < 1e-12) = 0;
phase_X2 = atan(im2, re2);
phase_X2(mag_X2 < 1e-12) = 0;

f1 = scf(1);
clf(f1);
f1.background = -2;
f1.figure_size = [900, 650];

subplot(2, 1, 1);
plot(w, mag_X2, "b-", "thickness", 2);
xtitle("Exercise 3b: Amplitude Spectrum of x2(n) = d(n)+d(n-1)+d(n-2)+d(n-3)", "Frequency w (rad/sample)", "|X2(w)|");
a = gca();
a.data_bounds = [-%pi, -0.2; %pi, 4.3];
xgrid(1);

subplot(2, 1, 2);
plot(w, phase_X2, "r-", "thickness", 2);
xtitle("Exercise 3b: Phase Spectrum of x2(n)", "Frequency w (rad/sample)", "Phase (rad)");
a = gca();
a.data_bounds = [-%pi, -%pi - 0.3; %pi, %pi + 0.3];
xgrid(1);
