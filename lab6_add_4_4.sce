// DSP Lab 6 - Additional Exercise 4.4
// Periodic signal x(n) = {..., 1, 0, 1, 2, 3(n=0), 2, 1, 0, 1, ...},  N = 6
// (a) signal, magnitude and phase spectra   (b) Parseval's relation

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

N  = 6;
xp = [3 2 1 0 1 2];                  // one period, n = 0..5
n  = -9:9;
x  = xp(pmodulo(n, N) + 1);

// DTFS: c_k = (1/N) sum x(n) exp(-j 2 pi k n / N)   (fft uses the same sign)
c = fft(xp) / N;
c = clean(c);                         // remove round-off imaginary parts
k = -6:6;
ck = c(pmodulo(k, N) + 1);
mag = abs(ck);
ph  = atan(imag(ck), real(ck));

disp("4.4 c_k, k = 0..5:"); disp(c);
mprintf("4.4 Parseval: (1/N) sum |x|^2 = %.6f   sum |c_k|^2 = %.6f\n", sum(xp.^2)/N, sum(abs(c).^2));

f = scf(4); clf(f); f.axes_size = [1350, 420];
subplot(1, 3, 1);
stem(n, x, color("blue"));
deco("$x(n),\ N = 6$", "$n$", "$x(n)$");

subplot(1, 3, 2);
stem(k, mag, color("blue"));
deco("$|c_k|$", "$k$", "$|c_k|$");

subplot(1, 3, 3);
stem(k, ph, color("red"));
ax = gca(); ax.data_bounds = [-6.5, -%pi; 6.5, %pi];
deco("$\angle c_k$", "$k$", "$\mathrm{phase\ (rad)}$");

xs2png(f, get_absolute_file_path("lab6_add_4_4.sce") + "../figures/sci_4_4.png");
