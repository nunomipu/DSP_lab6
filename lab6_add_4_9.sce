// DSP Lab 6 - Additional Exercise 4.9
// Magnitude and phase spectra for parts (a), (f), (g)
// (a) x(n) = u(n) - u(n-6)           X = exp(-j5w/2) sin(3w)/sin(w/2)
// (f) x(n) = 2 - n/2,  |n| <= 4       X = 2 sin(9w/2)/sin(w/2) + j sum_{n=1}^{4} n sin(nw)
// (g) x(n) = {-2,-1,0,1,2}            X = -2j (sin w + 2 sin 2w)

clear;

function X = dtft(x, n, w)            // X(w) = sum_n x(n) exp(-j w n)
    X = (exp(-%i * w(:) * n(:)') * x(:)).';
endfunction

function ph = phase_of(X)
    ph = atan(imag(X), real(X));
    ph(abs(X) < 1e-9) = %nan;         // phase undefined where |X| = 0
endfunction

function deco(ttl, xl, yl)
    title(ttl, "fontsize", 3); xlabel(xl, "fontsize", 3); ylabel(yl, "fontsize", 3);
    a = gca(); a.font_size = 2; a.grid = [1 1] * color(215, 215, 215);
endfunction

w = linspace(-%pi, %pi, 4000);         // even number of points: w = 0 is not on the grid

na = 0:5;   xa = ones(na);
nf = -4:4;  xf = 2 - nf/2;
ng = -2:2;  xg = ng;

Xa = dtft(xa, na, w);
Xf = dtft(xf, nf, w);
Xg = dtft(xg, ng, w);

// compare the DTFT sums with the closed-form results derived in the report
Xa_cf = exp(-%i*5*w/2) .* sin(3*w) ./ sin(w/2);
Xf_cf = 2*sin(9*w/2) ./ sin(w/2) + %i*(sin(w) + 2*sin(2*w) + 3*sin(3*w) + 4*sin(4*w));
Xg_cf = -2*%i*(sin(w) + 2*sin(2*w));
mprintf("4.9 max error  (a) %.2e   (f) %.2e   (g) %.2e\n", ..
        max(abs(Xa - Xa_cf)), max(abs(Xf - Xf_cf)), max(abs(Xg - Xg_cf)));

names = ["$\mathrm{(a)}\ x(n) = u(n) - u(n-6)$", ..
         "$\mathrm{(f)}\ x(n) = 2 - n/2,\ |n| \leq 4$", ..
         "$\mathrm{(g)}\ x(n) = \{-2,-1,0,1,2\}$"];
XX = [Xa; Xf; Xg];

f = scf(9); clf(f); f.axes_size = [1100, 900];
for i = 1:3
    subplot(3, 2, 2*i - 1);
    plot(w/%pi, abs(XX(i, :))); e = gce(); e.children.thickness = 2;
    deco(part(names(i), 1:length(names(i))-1) + ":\ |X(\omega)|$", "$\omega/\pi$", "$|X(\omega)|$");

    subplot(3, 2, 2*i);
    plot(w/%pi, phase_of(XX(i, :))); e = gce(); e.children.thickness = 2; e.children.foreground = color("red");
    ax = gca(); ax.data_bounds = [-1, -3.5; 1, 3.5];
    deco(part(names(i), 1:length(names(i))-1) + ":\ \angle X(\omega)$", "$\omega/\pi$", "$\mathrm{phase\ (rad)}$");
end

xs2png(f, get_absolute_file_path("lab6_add_4_9.sce") + "../figures/sci_4_9.png");
