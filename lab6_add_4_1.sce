// DSP Lab 6 - Additional Exercise 4.1
// Full-wave rectified sinusoid x_a(t) = A|sin(pi t / tau)|, period Tp = tau
// Fourier coefficients: c_k = 2A / (pi (1 - 4k^2))
// (c) plot the power spectral density |c_k|^2, (d) check Parseval's relation

clear;

function stem(n, y, col)
    plot2d3(n, y);
    e = gce(); e.children.foreground = col; e.children.thickness = 2;
    plot(n, y, "o");
    e = gce(); p = e.children;
    p.mark_foreground = col; p.mark_background = col; p.mark_size = 4;
    r = max(max(y) - min(0, min(y)), 1e-6);          // add a margin around the stems
    xl = [min(n) - 0.6; max(n) + 0.6];
    plot(xl, [0; 0], "k-");
    a = gca(); a.data_bounds = [xl(1), min(0, min(y)) - 0.08*r; xl(2), max(0, max(y)) + 0.1*r];
endfunction

function deco(ttl, xl, yl)
    title(ttl, "fontsize", 3); xlabel(xl, "fontsize", 3); ylabel(yl, "fontsize", 3);
    a = gca(); a.font_size = 2; a.grid = [1 1] * color(215, 215, 215);
endfunction

A = 1; tau = 1;
t  = linspace(-1.5*tau, 2.5*tau, 2000);
xa = A * abs(sin(%pi * t / tau));

k  = -5:5;
ck = 2*A ./ (%pi * (1 - 4*k.^2));     // line spectrum (real, even)
Pk = ck.^2;                            // power density spectrum

// (d) Parseval: time-domain power vs. sum of |c_k|^2
P_time = A^2 / 2;
kk     = -20000:20000;
P_freq = sum((2*A ./ (%pi * (1 - 4*kk.^2))).^2);
mprintf("4.1  P (time) = %.6f   sum|c_k|^2 = %.6f\n", P_time, P_freq);
mprintf("4.1  DC + first harmonic carry %.2f %% of the power\n", 100*(Pk(6) + 2*Pk(7))/P_time);

f = scf(1); clf(f); f.axes_size = [1350, 420];
subplot(1, 3, 1);
plot(t / tau, xa); e = gce(); e.children.thickness = 2;
deco("$x_a(t)=A|\sin(\pi t/\tau)|$", "$t/\tau$", "$x_a(t)$");

subplot(1, 3, 2);
stem(k, ck, color("blue"));
deco("$c_k = 2A/[\pi(1-4k^2)]$", "$F\ (\mathrm{units\ of}\ F_0 = 1/\tau)$", "$c_k$");

subplot(1, 3, 3);
stem(k, Pk, color("red"));
deco("$\mathrm{PSD}:\ |c_k|^2$", "$F\ (\mathrm{units\ of}\ F_0 = 1/\tau)$", "$|c_k|^2$");

xs2png(f, get_absolute_file_path("lab6_add_4_1.sce") + "../figures/sci_4_1.png");
