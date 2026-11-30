// DSP Lab 6 - Additional Exercise 4.10 (illustration, not required by the problem)
// Sequences obtained from the inverse Fourier transforms
// (a) high-pass:  x(n) = delta(n) - sin(w0 n)/(pi n),              w0 = pi/4
// (b) cos^2(w):   x(n) = 1/4 delta(n+2) + 1/2 delta(n) + 1/4 delta(n-2)
// (c) band-pass:  x(n) = 2 cos(w0 n) sin(dw n/2)/(pi n),           w0 = pi/2, dw = pi/4
// (d) Fig. P4.10: x(n) = [sin(pi n/8)+sin(3pi n/8)-sin(3pi n/4)-sin(7pi n/8)]/(pi n), x(0) = 7/8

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

n  = -20:20;
nz = n; nz(n == 0) = 1;                // avoid 0/0, n = 0 is set separately

w0 = %pi/4;
xa = -sin(w0*n) ./ (%pi*nz);           xa(n == 0) = 1 - w0/%pi;

nb = -5:5;
xb = zeros(nb); xb(nb == 0) = 0.5; xb(abs(nb) == 2) = 0.25;

wc = %pi/2; dw = %pi/4;
xc = 2*cos(wc*n) .* sin(dw*n/2) ./ (%pi*nz);   xc(n == 0) = dw/%pi;

xd = (sin(%pi*n/8) + sin(3*%pi*n/8) - sin(3*%pi*n/4) - sin(7*%pi*n/8)) ./ (%pi*nz);
xd(n == 0) = 7/8;

// check (d): numerical inverse transform of the piecewise-constant spectrum
wg = linspace(-%pi, %pi, 200001); dwg = wg(2) - wg(1);
aw = abs(wg);
Xd = 2*(aw < %pi/8) + 1*(aw >= %pi/8 & aw < 3*%pi/8) + 1*(aw >= 6*%pi/8 & aw < 7*%pi/8) + 2*(aw >= 7*%pi/8);
for m = 0:3
    xnum = sum(Xd .* cos(wg*m)) * dwg / (2*%pi);
    mprintf("4.10(d) n = %d  numeric = %.4f   formula = %.4f\n", m, xnum, xd(n == m));
end

f = scf(10); clf(f); f.axes_size = [1100, 650];
subplot(2, 2, 1); stem(n, xa, color("blue"));
deco("$\mathrm{(a)\ high\mbox{-}pass},\ \omega_0 = \pi/4$", "$n$", "$x(n)$");
subplot(2, 2, 2); stem(nb, xb, color("blue"));
deco("$\mathrm{(b)}\ X(\omega) = \cos^2\omega$", "$n$", "$x(n)$");
subplot(2, 2, 3); stem(n, xc, color("blue"));
deco("$\mathrm{(c)\ band\mbox{-}pass},\ \omega_0 = \pi/2,\ \delta\omega = \pi/4$", "$n$", "$x(n)$");
subplot(2, 2, 4); stem(n, xd, color("blue"));
deco("$\mathrm{(d)\ spectrum\ of\ Fig.\ P4.10}$", "$n$", "$x(n)$");

xs2png(f, get_absolute_file_path("lab6_add_4_10.sce") + "../figures/sci_4_10.png");
