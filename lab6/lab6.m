clear; close all;
% ЛР6, вариант 13: W(s) = 2(0.2s+1)/(0.1s^2+2.8s+1), g(t) = 2sin(2.5t), tп = 1.7 c, sigma_max = 14%
save_png = false;                          % true - сохранить графики в Paper/images (заменит картинки отчета)
imgdir = fullfile('Paper', 'images');
WN = [0.4 2]; WD = [0.1 2.8 1];            % числитель и знаменатель объекта
W = tf(WN, WD);
A = 2; om = 2.5;                           % амплитуда и частота задающего воздействия
tp_req = 1.7; delta = 0.05;                % желаемое время переходного процесса и ширина трубки

%% Задание 1. ПИД-регулятор (10), полином Баттерворта 4-го порядка
w0 = 6.9 / tp_req;                         % 6.9 - нормированное время для n = 4 (таблица 2)
i = 1:4;
a = real(poly(w0 * exp(1j * (pi/2 + (2*i - 1) / 8 * pi))));   % [1 a3 a2 a1 a0]
% 0.1*Tf*a(s) = s(Tf*s+1)(0.1s^2+2.8s+1) + (0.4s+2)(Kd*s^2+Kp*s+Ki), неизвестные [Kp; Ki; Kd; Tf]
M = [0,   0,   0.4, 2.8 - 0.1*a(2);
     0.4, 0,   2,   1 - 0.1*a(3);
     2,   0.4, 0,   -0.1*a(4);
     0,   2,   0,   -0.1*a(5)];
x = M \ [-0.1; -2.8; -1; 0];
Kp = x(1); Ki = x(2); Kd = x(3); Tf = x(4);
fprintf('Задание 1: w0 = %.4f, Kp = %.4f, Ki = %.4f, Kd = %.4f, Tf = %.5f\n', w0, Kp, Ki, Kd, Tf);
H1 = tf([Kd Kp Ki], [Tf 1 0]);
Wc1 = feedback(H1 * W, 1);
disp('полюса:'); disp(pole(Wc1)); disp('нули:'); disp(zero(Wc1));


%% Задание 2. Регулятор общего вида 3-го порядка, полином Ньютона 5-го порядка
w0 = 9.2 / tp_req;                         % 9.2 - нормированное время для n = 5 (таблица 4)
a = poly(-w0 * ones(1, 5));                % (s + w0)^5
% (a3*s+a2)(s^2+om^2)(0.1s^2+2.8s+1) + (0.4s+2)(b3*s^3+b2*s^2+b1*s+b0) = a(s), неизвестные [a3; a2; b3; b2; b1; b0]
A4 = conv([1 0 om^2], WD);
M = zeros(6, 6);
M(1:5, 1) = A4'; M(2:6, 2) = A4';
for k = 1:4
    M(k + 1, 2 + k) = 0.4; M(k + 2, 2 + k) = 2;
end
x = M \ a';
HN = x(3:6)'; HD = conv(x(1:2)', [1 0 om^2]);
fprintf('Задание 2: w0 = %.4f\n', w0);
fprintf('  HN = [%s]\n  HD = [%s]\n', num2str(HN / x(1), '%.5g  '), num2str(HD / x(1), '%.5g  '));
H2 = tf(HN, HD);
Wc2 = feedback(H2 * W, 1);
disp('полюса:'); disp(pole(Wc2)); disp('нули:'); disp(zero(Wc2));

%% Переходные характеристики и показатели качества
sys = {Wc1, Wc1c, Wc2};
names = {'t1_step', 't1_step_corr', 't2_step'};
T = [6 4 4];
for n = 1:3
    t = linspace(0, T(n), 60001)';
    h = step(sys{n}, t);
    hy = dcgain(sys{n});                   % установившееся значение
    k = find(abs(h - hy) > delta * abs(hy), 1, 'last');   % последняя точка вне трубки
    tp = t(k + 1);
    sigma = max(0, (max(h) - hy) / abs(hy) * 100);
    fprintf('%s: h_уст = %.4f, tп = %.3f c, sigma = %.2f%%, min h = %.3f\n', names{n}, hy, tp, sigma, min(h));
    fig = figure; hold on; grid on;
    plot(t, h, 'LineWidth', 1.5, 'DisplayName', sprintf('h(t): \\sigma = %.1f%%', sigma));
    plot(t([1 end]), hy * (1 + delta) * [1 1], 'k--', 'DisplayName', '\pm5% от h_{уст}');
    plot(t([1 end]), hy * (1 - delta) * [1 1], 'k--', 'HandleVisibility', 'off');
    plot([tp tp], [min(h) max(h)], 'r:', 'LineWidth', 1.5, 'DisplayName', sprintf('t_п = %.2f c', tp));
    xlabel('t, c'); ylabel('h(t)'); legend('Location', 'best');
    if save_png, print(fig, fullfile(imgdir, [names{n} '.png']), '-dpng', '-r200'); end
end

%% Слежение за g(t) = A sin(om t)
t = linspace(0, 10, 100001)';
g = A * sin(om * t);
y = lsim(Wc2, g, t);
e = g - y;
fprintf('слежение: max|e| = %.3f, max|e| при t > 3 c: %.1e\n', max(abs(e)), max(abs(e(t > 3))));
fig = figure; hold on; grid on;
plot(t, y, 'LineWidth', 1.5, 'DisplayName', 'y(t)');
plot(t, g, '--', 'LineWidth', 1.5, 'DisplayName', 'g(t)');
xlabel('t, c'); ylabel('y(t), g(t)'); legend('Location', 'best');
if save_png, print(fig, fullfile(imgdir, 't2_track.png'), '-dpng', '-r300'); end
fig = figure; hold on; grid on;
plot(t, e, 'LineWidth', 1.5);
xlabel('t, c'); ylabel('e(t)');
if save_png, print(fig, fullfile(imgdir, 't2_err.png'), '-dpng', '-r300'); end
