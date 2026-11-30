// DSP Lab 6 - Additional Exercise 4.11
// x(n) = {1, 0, -1, 2(n=0), 3},  X(w) = X_R(w) + j X_I(w)
// Y(w) = X_I(w) + X_R(w) exp(j2w)  ->  y(n) = x_e(n+2) - j x_o(n)

clear;

function X = dtft(x, n, w)
    X = (exp(-%i * w(:) * n(:)') * x(:)).';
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

nx = -3:1;
x  = [1 0 -1 2 3];

// even and odd parts on the symmetric axis n = -3..3
n   = -3:3;
xx  = zeros(n);  xx(1:5) = x;          // x(n)  on n = -3..3
xr  = xx($:-1:1);                       // x(-n) on n = -3..3
xe  = (xx + xr) / 2;
xo  = (xx - xr) / 2;

// y(n) = x_e(n+2) - j x_o(n) on n = -5..3
ny = -5:3;
y  = zeros(ny);
y(1:7) = y(1:7) + xe;                   // x_e(n+2): sample x_e(m) sits at n = m - 2
y(3:9) = y(3:9) - %i * xo;              // -j x_o(n)
disp("4.11 y(n), n = -5..3:"); disp(y.');

// check: DTFT of y must equal X_I + X_R exp(j2w)
w  = linspace(-%pi, %pi, 2001);
X  = dtft(x, nx, w);
Y  = imag(X) + real(X) .* exp(2*%i*w);
mprintf("4.11 max |DTFT{y} - Y| = %.2e\n", max(abs(dtft(y, ny, w) - Y)));

f = scf(11); clf(f); f.axes_size = [1350, 420];
subplot(1, 3, 1); stem(nx, x, color("blue"));
ax = gca(); ax.data_bounds = [-5.5, -1.5; 3.5, 3.5];
deco("$x(n)$", "$n$", "$x(n)$");
subplot(1, 3, 2); stem(ny, real(y), color("blue"));
ax = gca(); ax.data_bounds = [-5.5, -0.5; 3.5, 2.5];
deco("$\mathrm{Re}\{y(n)\} = x_e(n+2)$", "$n$", "$\mathrm{Re}\{y(n)\}$");
subplot(1, 3, 3); stem(ny, imag(y), color("red"));
ax = gca(); ax.data_bounds = [-5.5, -2.5; 3.5, 2.5];
deco("$\mathrm{Im}\{y(n)\} = -x_o(n)$", "$n$", "$\mathrm{Im}\{y(n)\}$");

xs2png(f, get_absolute_file_path("lab6_add_4_11.sce") + "../figures/sci_4_11.png");
