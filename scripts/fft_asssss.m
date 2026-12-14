%% post_process
Vo_log   = out.Vo_log;     % Vao, Vbo, Vco
Vabc_log = out.Vabc_log;   % Van, Vbn, Vcn
Iabc_log = out.Iabc_log;   % Ia, Ib, Ic


Ts = 1e-6;  f0 = 50;  Ncyc = 5;
N   = round(Ncyc/(f0*Ts));           
seg = @(x) x(end-N+1:end, :);

Vo   = seg(Vo_log);                   
Vabc = seg(Vabc_log);
Iabc = seg(Iabc_log);

vao = Vo(:,1);                       
van = Vabc(:,1); vbn = Vabc(:,2); vcn = Vabc(:,3);
vab = van - vbn; vbc = vbn - vcn; vca = vcn - van;  
ia  = Iabc(:,1);

spec = @(x) abs(fft(x))/N*2;
h    = (0:N-1)'/Ncyc;

sigs = {'Vao', vao; 'Van', van; 'Vab', vab};
for k = 1:size(sigs,1)
    X = spec(sigs{k,2});
    fprintf('%s: 1st=%.1f  3rd=%.1f  5th=%.2f  7th=%.2f  11th=%.1f  13th=%.1f\n', ...
        sigs{k,1}, X(Ncyc+1), X(3*Ncyc+1), X(5*Ncyc+1), X(7*Ncyc+1), ...
        X(11*Ncyc+1), X(13*Ncyc+1));
end

Xi  = spec(ia);
THD = 100*sqrt(sum(Xi(Ncyc*(2:50)+1).^2)) / Xi(Ncyc+1);
fprintf('Ia: fundamental = %.2f A (peak),  THD = %.2f %%\n', Xi(Ncyc+1), THD);

figure; stem(h(1:Ncyc*25), Xi(1:Ncyc*25));
xlabel('Harmonic order'); ylabel('|I_a| (A)'); grid on

%% diagnose.m 
one = round(1/(f0*Ts));               
vm  = vao(end-one+1:end);               
th  = 2*pi*(0:one-1)'/one;          
a   = alpha_rad;
q   = mod(th, pi);  sgn = 1 - 2*(th >= pi);       
q(q > pi/2) = pi - q(q > pi/2);                
vid = sgn .* (((q>=a(1)) & (q<a(2))) | (q>=a(3))) * 400;

figure; plot(th*180/pi, vm, th*180/pi, vid, '--', 'LineWidth', 1.2); grid on
legend('Vao measured','Vao ideal'); xlabel('Angle (deg)'); ylabel('V')

% فحوصات سريعة
fprintf('Stop time = %.3f s,  samples = %d\n', out.tout(end), size(Vo_log,1));
fprintf('Time step = %.2e s\n', out.tout(2)-out.tout(1));
%% mid_check.m 
t   = out.tout(end-N+1:end);            
T   = 0.02;
a   = deg2rad([24.42070267 38.20632666 48.65035003]);


th  = mod(2*pi*t/T, 2*pi);
q   = mod(th, pi);  sgn = 1 - 2*(th >= pi);
q(q > pi/2) = pi - q(q > pi/2);
on  = ((q>=a(1)) & (q<a(2))) | (q>=a(3));
s   = sgn .* on;

z   = (s == 0);                     
fprintf('zero state, ia>0: mean Vao = %7.1f V  (%d samples)\n', mean(vao(z & ia>0)), nnz(z & ia>0));
fprintf('zero state, ia<0: mean Vao = %7.1f V  (%d samples)\n', mean(vao(z & ia<0)), nnz(z & ia<0));
%% region_check
T = 0.02;  a = deg2rad([24.42070267 38.20632666 48.65035003]);
t  = out.tout(end-N+1:end);
th = mod(2*pi*t/T, 2*pi);
q  = mod(th, pi);  q(q > pi/2) = pi - q(q > pi/2);   
regs = { 'zero #1 (0 -> a1)',  q <  a(1);
         'zero #2 (a2 -> a3)', (q >= a(2)) & (q < a(3)) };

for k = 1:size(regs,1)
    r = regs{k,2};
    clamped = abs(vao) > 300;               
    fprintf('%-20s: %5.1f %% clamped to +-400 V  (mean|Vao| = %.0f V)\n', ...
            regs{k,1}, 100*mean(clamped(r)), mean(abs(vao(r))));
end