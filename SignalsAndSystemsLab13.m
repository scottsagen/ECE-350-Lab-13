% Signals and systems lab 13
%% Part 1
% 1-1
b = [2 1];
a = [1 4 51];
zs = roots(b);
ps = roots(a);

% 1-2
[ps, zs] = cpzplot(b, a);

% 1-4
b2 = [1 -3];
a2 = [1 5 6];


figure;

% ROC 1
subplot(3,1,1);
cpzplot(b2, a2, 0);
title('SS ROC: Re(s) > -2');

% ROC 2
subplot(3,1,2);
cpzplot(b2, a2, -2.5);
title('SS ROC: -3 < Re(s) < -2');

% ROC 3
subplot(3,1,3);
cpzplot(b2, a2, -4);
title('SS ROC: Re(s) < -3');

%% Part 2
% 2-1 
b1 = [1 -0.5];
a1 = [1 3 6];

% 2-2
[ps1, zs1] = cpzplot(b1, a1);

% 2-3
omega   = -25.5 : 0.1 : 25.6;  
imag_ax = 1j * omega;         

% 2-4
polevectors = ones(2,1) * imag_ax - ps1 * ones(1,512);
zerovectors = ones(1,1) * imag_ax - zs1 * ones(1,512);

% poledists = abs(imag_ax - ps1);
% zerodists = abs(imag_ax - zs1);

% 2-6
%magnitudes
polelength1 = abs(polevectors(1,:)); 
polelength2 = abs(polevectors(2,:));   

% angles
poleangle1  = angle(polevectors(1,:));
poleangle2  = angle(polevectors(2,:)); 

% 2-7
zerolength1 = abs(zerovectors(1,:));
zeroangle1  = angle(zerovectors(1,:));

% 2-8
figure(1);

% Plots
subplot(4,1,1);
plot(omega, zerolength1);
xlabel('\omega'); ylabel('Distance to zero');
title('SS Zero distance vs \omega');

subplot(4,1,2);
plot(omega, polelength1, '-', omega, polelength2, '--');
xlabel('\omega'); ylabel('Distance to poles');
legend('pole 1','pole 2');
title('SS Pole distances vs \omega');

% 2-9 
figure(2);

% Plots
subplot(4,1,1);
plot(omega, zerolength1);
xlabel('\omega'); ylabel('Distance to zero');
title('SS Zero distance vs \omega');

subplot(4,1,2);
plot(omega, 1./polelength1, '-', omega, 1./polelength2, '--');
xlabel('\omega'); ylabel('1 / distance to poles');
legend('1/pole 1','1/pole 2');
title('SS Inverse pole distances vs \omega');

% 2-10

Hmag1 = zerolength1 ./ (polelength1 .* polelength2);

figure(1)
subplot(4,1,3);
plot(omega, Hmag1);
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS |H(j\omega)| 1');


Hmag2 = zerolength1 .* (1./polelength1) .* (1./polelength2);

figure(2)
subplot(4,1,3);
plot(omega, Hmag2);
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS |H(j\omega)| 2');

% 2-11
H1 = freqs(b1, a1, omega);

figure(1)
subplot(4,1,4);
plot(omega, abs(H1));
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS Magnitude from freqs');

figure(2)
subplot(4,1,4);
plot(omega, abs(H1));
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SSvMagnitude from freqs');

% 2-12
phase = zeroangle1 - (poleangle1 + poleangle2); 

figure(3)

subplot(4,1,1);
plot(omega, zeroangle1);
xlabel('\omega'); ylabel('angle (zero)');
title('SS Zero angle vs \omega');

subplot(4,1,2);
plot(omega, poleangle1, '-', omega, poleangle2, '--');
xlabel('\omega'); ylabel('angle (poles)');
legend('pole 1','pole 2');
title('SS Pole angles vs \omega');

subplot(4,1,3);
plot(omega, phase);
xlabel('\omega'); ylabel('phase');
title('SS Total phase ');

subplot(4,1,4);
plot(omega, unwrap(angle(H1)));
xlabel('\omega'); ylabel('phase');
title('SS Phase from freqs');

% 2-13
sys1 = tf(b1, a1);   

figure;
bode(sys1);
grid on;
title('SS Bode plot of H(s)');

%% 2-14 NEW H(s)

b2 = [1 4 25];       
a2 = [1 2 48 52];       

% 2-2 for new system
[ps2, zs2] = cpzplot(b2, a2);

% 2-3 uses same omega, imag_ax 

% 2-4 for new system
polevectors2 = ones(3,1) * imag_ax - ps2 * ones(1,512); 
zerovectors2 = ones(2,1) * imag_ax - zs2 * ones(1,512);   

% 2-6 
pole2length1 = abs(polevectors2(1,:));
pole2length2 = abs(polevectors2(2,:));
pole2length3 = abs(polevectors2(3,:));

pole2angle1  = angle(polevectors2(1,:));
pole2angle2  = angle(polevectors2(2,:));
pole2angle3  = angle(polevectors2(3,:));

% 2-7 
zero2length1 = abs(zerovectors2(1,:));
zero2length2 = abs(zerovectors2(2,:));

zero2angle1  = angle(zerovectors2(1,:));
zero2angle2  = angle(zerovectors2(2,:));

% 2-8 
figure(4);

subplot(4,1,1);
plot(omega, zero2length1, '-', omega, zero2length2, '--');
xlabel('\omega'); ylabel('Distance to zeros');
legend('zero 1','zero 2');
title('SS Zero distances vs \omega');

subplot(4,1,2);
plot(omega, pole2length1, '-', omega, pole2length2, '--', omega, pole2length3, ':');
xlabel('\omega'); ylabel('Distance to poles');
legend('pole 1','pole 2','pole 3');
title('SS Pole distances vs \omega');

% 2-9 
figure(5);

subplot(4,1,1);
plot(omega, zero2length1, '-', omega, zero2length2, '--');
xlabel('\omega'); ylabel('Distance to zeros');
legend('zero 1','zero 2');
title('SS Zero distances vs \omega');

subplot(4,1,2);
plot(omega, 1./pole2length1, '-',  ...
     omega, 1./pole2length2, '--', ...
     omega, 1./pole2length3, ':');
xlabel('\omega'); ylabel('1 / distance to poles');
legend('1/pole 1','1/pole 2','1/pole 3');
title('SS Inverse pole distances vs \omega');

% 2-10 

zero_prod2 = zero2length1 .* zero2length2;

pole_prod2 = pole2length1 .* pole2length2 .* pole2length3;

H2mag1 = zero_prod2 ./ pole_prod2;

figure(4)
subplot(4,1,3);
plot(omega, H2mag1);
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS |H(j\omega)| 1');

H2mag2 = zero2length1 .* zero2length2 .* ...
         (1./pole2length1) .* (1./pole2length2) .* (1./pole2length3);

figure(5)
subplot(4,1,3);
plot(omega, H2mag2);
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS |H(j\omega)| 2');

% 2-11 frequency response for new system
H2 = freqs(b2, a2, omega);

figure(4)
subplot(4,1,4);
plot(omega, abs(H2));
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS Magnitude from freqs');

figure(5)
subplot(4,1,4);
plot(omega, abs(H2));
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS Magnitude from freqs');

% 2-12 phase for new system 
phase2 = (zero2angle1 + zero2angle2) - ...
         (pole2angle1 + pole2angle2 + pole2angle3);

figure(6)

subplot(4,1,1);
plot(omega, zero2angle1, '-', omega, zero2angle2, '--');
xlabel('\omega'); ylabel('angle (zeros)');
legend('zero 1','zero 2');
title('SS Zero angles vs \omega');

subplot(4,1,2);
plot(omega, pole2angle1, '-', ...
     omega, pole2angle2, '--', ...
     omega, pole2angle3, ':');
xlabel('\omega'); ylabel('angle (poles)');
legend('pole 1','pole 2','pole 3');
title('SS Pole angles vs \omega');

subplot(4,1,3);
plot(omega, phase2);
xlabel('\omega'); ylabel('phase');
title('SS Total phase');

subplot(4,1,4);
plot(omega, unwrap(angle(H2)));
xlabel('\omega'); ylabel('phase');
title('SS Phase from freqs');

% 2-13 Bode plot for new system
sys2 = tf(b2, a2);

figure;
bode(sys2);
grid on;
title('SS Bode plot of new H(s)');

%% 2-15 H(s) = (s-1)/((s+2)(s^2+2s+17))

b3 = [1 -1];
a3 = [1 4 21 34];

% 2-2 
[ps3, zs3] = cpzplot(b3, a3);

% 2-3 uses same omega and imag_ax 

% 2-4 
polevectors3 = ones(3,1) * imag_ax - ps3 * ones(1,512);   
zerovectors3 = ones(1,1) * imag_ax - zs3 * ones(1,512);   

% 2-6 
pole3length1 = abs(polevectors3(1,:));
pole3length2 = abs(polevectors3(2,:));
pole3length3 = abs(polevectors3(3,:));

pole3angle1  = angle(polevectors3(1,:));
pole3angle2  = angle(polevectors3(2,:));
pole3angle3  = angle(polevectors3(3,:));

% 2-7 
zero3length1 = abs(zerovectors3(1,:));
zero3angle1  = angle(zerovectors3(1,:));

% 2-8 
figure(7);

subplot(4,1,1);
plot(omega, zero3length1);
xlabel('\omega'); ylabel('Distance to zero');
title('SS Zero distance vs \omega');

subplot(4,1,2);
plot(omega, pole3length1, '-', ...
     omega, pole3length2, '--', ...
     omega, pole3length3, ':');
xlabel('\omega'); ylabel('Distance to poles');
legend('pole 1','pole 2','pole 3');
title('SS Pole distances vs \omega');

% 2-9 
figure(8);

subplot(4,1,1);
plot(omega, zero3length1);
xlabel('\omega'); ylabel('Distance to zero');
title('SS Zero distance vs \omega');

subplot(4,1,2);
plot(omega, 1./pole3length1, '-', ...
     omega, 1./pole3length2, '--', ...
     omega, 1./pole3length3, ':');
xlabel('\omega'); ylabel('1 / distance to poles');
legend('1/pole 1','1/pole 2','1/pole 3');
title('SS Inverse pole distances vs \omega');

% 2-10 

zero3_prod = zero3length1;

pole3_prod = pole3length1 .* pole3length2 .* pole3length3;

H3mag1 = zero3_prod ./ pole3_prod;

figure(7)
subplot(4,1,3);
plot(omega, H3mag1);
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS |H(j\omega)| 1');

H3mag2 = zero3length1 .* ...
         (1./pole3length1) .* (1./pole3length2) .* (1./pole3length3);

figure(8)
subplot(4,1,3);
plot(omega, H3mag2);
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS |H(j\omega)| 2');

% 2-11 
H3 = freqs(b3, a3, omega);

figure(7)
subplot(4,1,4);
plot(omega, abs(H3));
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS Magnitude from freqs');

figure(8)
subplot(4,1,4);
plot(omega, abs(H3));
xlabel('\omega'); ylabel('|H(j\omega)|');
title('SS Magnitude from freqs');

% 2-12 
phase3 = zero3angle1 - (pole3angle1 + pole3angle2 + pole3angle3);

figure(9)

subplot(4,1,1);
plot(omega, zero3angle1);
xlabel('\omega'); ylabel('angle (zero)');
title('SS Zero angle vs \omega');

subplot(4,1,2);
plot(omega, pole3angle1, '-', ...
     omega, pole3angle2, '--', ...
     omega, pole3angle3, ':');
xlabel('\omega'); ylabel('angle (poles)');
legend('pole 1','pole 2','pole 3');
title('SS Pole angles vs \omega');

subplot(4,1,3);
plot(omega, phase3);
xlabel('\omega'); ylabel('phase');
title('SS Total phase');

subplot(4,1,4);
plot(omega, unwrap(angle(H3)));
xlabel('\omega'); ylabel('phase');
title('SS Phase from freqs');

% 2-13 Bode plot
sys3 = tf(b3, a3);

figure;
bode(sys3);
grid on;
title('SS Bode plot of H(s)');