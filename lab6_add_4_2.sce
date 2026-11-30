// DSP Lab 6 - Additional Exercise 4.2
// (a) x_a(t) = A exp(-a t) u(t)  ->  X_a(F) = A / (a + j 2 pi F)
// (b) x_a(t) = A exp(-a|t|)      ->  X_a(F) = 2aA / (a^2 + (2 pi F)^2)
// Magnitude and phase spectra, A = 1, a = 1

clear;

function deco(ttl, xl, yl)
    title(ttl, "fontsize", 3); xlabel(xl, "fontsize", 3); ylabel(yl, "fontsize", 3);
    a = gca(); a.font_size = 2; a.grid = [1 1] * color(215, 215, 215);
endfunction

A = 1; a = 1;
F = linspace(-1, 1, 2001);

Xa = A ./ (a + %i * 2 * %pi * F);
Xb = 2 * a * A ./ (a^2 + (2 * %pi * F).^2);

// numerical check of (b): integrate A exp(-a|t|) exp(-j 2 pi F t) for a few F
t  = linspace(-40, 40, 400001); dt = t(2) - t(1);
for F0 = [0, 0.2, 0.7]
    Xnum = sum(A * exp(-a * abs(t)) .* exp(-%i * 2 * %pi * F0 * t)) * dt;
    mprintf("4.2(b) F = %.1f  numeric = %.6f   formula = %.6f\n", F0, real(Xnum), 2*a*A/(a^2 + (2*%pi*F0)^2));
end

f = scf(2); clf(f); f.axes_size = [1100, 650];

subplot(2, 2, 1);
plot(F, abs(Xa)); e = gce(); e.children.thickness = 2;
plot(F, (A / a / sqrt(2)) * ones(F), "k--");       // -3 dB level
deco("$\mathrm{(a)}\ |X_a(F)| = A/\sqrt{a^2+(2\pi F)^2}$", "$F\ \mathrm{(Hz)}$", "$|X_a(F)|$");

subplot(2, 2, 2);
plot(F, atan(imag(Xa), real(Xa))); e = gce(); e.children.thickness = 2; e.children.foreground = color("red");
deco("$\mathrm{(a)}\ \angle X_a(F) = -\arctan(2\pi F/a)$", "$F\ \mathrm{(Hz)}$", "$\mathrm{phase\ (rad)}$");

subplot(2, 2, 3);
plot(F, abs(Xb)); e = gce(); e.children.thickness = 2;
deco("$\mathrm{(b)}\ |X_a(F)| = 2aA/(a^2+(2\pi F)^2)$", "$F\ \mathrm{(Hz)}$", "$|X_a(F)|$");

subplot(2, 2, 4);
plot(F, atan(imag(Xb), real(Xb))); e = gce(); e.children.thickness = 2; e.children.foreground = color("red");
ax = gca(); ax.data_bounds = [-1, -%pi/2; 1, %pi/2];
deco("$\mathrm{(b)}\ \angle X_a(F) = 0$", "$F\ \mathrm{(Hz)}$", "$\mathrm{phase\ (rad)}$");

xs2png(f, get_absolute_file_path("lab6_add_4_2.sce") + "../figures/sci_4_2.png");
