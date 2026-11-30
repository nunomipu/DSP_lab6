// DSP Lab 6 - Additional Exercise 4.5
// x(n) = 2 + 2cos(pi n/4) + cos(pi n/2) + 0.5 cos(3 pi n/4),  N = 8
// (a) power density spectrum |c_k|^2   (b) power of the signal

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

N = 8;
n = -8:16;
x = 2 + 2*cos(%pi*n/4) + cos(%pi*n/2) + 0.5*cos(3*%pi*n/4);

x0 = 2 + 2*cos(%pi*(0:N-1)/4) + cos(%pi*(0:N-1)/2) + 0.5*cos(3*%pi*(0:N-1)/4);
c  = clean(fft(x0) / N);              // DTFS coefficients over one period
P  = abs(c).^2;                        // power density spectrum
disp("4.5 c_k, k = 0..7:"); disp(c);
mprintf("4.5 power: time = %.4f   frequency = %.4f\n", sum(x0.^2)/N, sum(P));

k  = -8:8;
Pk = P(pmodulo(k, N) + 1);

f = scf(5); clf(f); f.axes_size = [1200, 420];
subplot(1, 2, 1);
stem(n, x, color("blue"));
deco("$x(n) = 2+2\cos\frac{\pi n}{4}+\cos\frac{\pi n}{2}+\frac{1}{2}\cos\frac{3\pi n}{4}$", "$n$", "$x(n)$");

subplot(1, 2, 2);
stem(k, Pk, color("red"));
for i = 1:length(k)
    if Pk(i) > 1e-9 then
        xstring(k(i) - 0.35, Pk(i) + 0.05, string(Pk(i))); t = gce(); t.font_size = 1;
    end
end
ax = gca(); ax.data_bounds = [-8.5, 0; 8.5, 4.6];
deco("$\mathrm{Power\ density\ spectrum}\ |c_k|^2,\ \omega_k = \pi k/4$", "$k$", "$|c_k|^2$");

xs2png(f, get_absolute_file_path("lab6_add_4_5.sce") + "../figures/sci_4_5.png");
