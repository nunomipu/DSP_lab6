// DSP Lab 6 - Additional Exercise 4.3
// Triangular pulse x(t) = 1 - |t|/tau, |t| <= tau
// (a) X_a(F) = tau sinc^2(F tau): magnitude and phase spectra
// (b),(c) periodic extension: c_k = (1/Tp) X_a(k/Tp)

clear;

function y = nsinc(x)              // normalised sinc: sin(pi x)/(pi x)
    y = ones(x);
    idx = find(x <> 0);
    y(idx) = sin(%pi * x(idx)) ./ (%pi * x(idx));
endfunction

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

tau = 1;
F = linspace(-4, 4, 4001);
X = tau * nsinc(F * tau).^2;

// check (a) by numerical integration at one frequency
t = linspace(-tau, tau, 200001); dt = t(2) - t(1);
Xnum = sum((1 - abs(t)/tau) .* cos(2*%pi*0.3*t)) * dt;
mprintf("4.3(a) F = 0.3  numeric = %.6f   formula = %.6f\n", Xnum, tau*nsinc(0.3*tau)^2);

f = scf(3); clf(f); f.axes_size = [1100, 650];

subplot(2, 2, 1);
plot(F, X); e = gce(); e.children.thickness = 2;
deco("$|X_a(F)| = \tau\,\mathrm{sinc}^2(F\tau),\ \tau = 1$", "$F$", "$|X_a(F)|$");

subplot(2, 2, 2);
plot(F, zeros(F)); e = gce(); e.children.thickness = 2; e.children.foreground = color("red");
ax = gca(); ax.data_bounds = [-4, -%pi/2; 4, %pi/2];
deco("$\angle X_a(F) = 0\ \ (X_a(F)\geq 0)$", "$F$", "$\mathrm{phase\ (rad)}$");

Tps = [2*tau, 4*tau];
for i = 1:2
    Tp = Tps(i);
    k  = -4*Tp:4*Tp;
    ck = (tau / Tp) * nsinc(k * tau / Tp).^2;
    subplot(2, 2, 2 + i);
    stem(k / Tp, ck, color("blue"));
    plot(F, X / Tp, "k--");                       // envelope (1/Tp) X_a(F)
    deco("$c_k\ \mathrm{at}\ F = k/T_p,\ T_p = " + string(Tp) + "\tau\ \ (\mathrm{dashed}: X_a(F)/T_p)$", "$F$", "$c_k$");
    mprintf("4.3(b) Tp = %d tau: c_0 = %.4f, c_1 = %.4f, c_2 = %.4f\n", Tp, ck(find(k==0)), ck(find(k==1)), ck(find(k==2)));
end

xs2png(f, get_absolute_file_path("lab6_add_4_3.sce") + "../figures/sci_4_3.png");
