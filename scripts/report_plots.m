%% report_plots.m 
one = N/Ncyc;                             
ix  = (N-2*one+1):N;                  
tt  = out.tout(end-N+1:end);  tt = tt(ix); tt = (tt - tt(1))*1000;  % ms

vbo = Vo(:,2);  vco = Vo(:,3);
ib  = Iabc(:,2); ic = Iabc(:,3);


show3(tt, [vao(ix) vbo(ix) vco(ix)], vao, {'V_{ao}','V_{bo}','V_{co}'}, 'Pole voltages', 'V', N, Ncyc);
show3(tt, [van(ix) vbn(ix) vcn(ix)], van, {'V_{an}','V_{bn}','V_{cn}'}, 'Load phase voltages', 'V', N, Ncyc);
show3(tt, [vab(ix) vbc(ix) vca(ix)], vab, {'V_{ab}','V_{bc}','V_{ca}'}, 'Line voltages', 'V', N, Ncyc);
show3(tt, [ia(ix) ib(ix) ic(ix)],    ia,  {'I_a','I_b','I_c'},          'Load currents', 'A', N, Ncyc);



fprintf('THD: Vao=%.1f%%  Van=%.1f%%  Vab=%.1f%%  Ia=%.2f%%\n', ...
        THDf(vao,N,Ncyc), THDf(van,N,Ncyc), THDf(vab,N,Ncyc), THDf(ia,N,Ncyc));

%% ---- local functions ----
function show3(t, X, xfft, names, ttl, unit, N, Ncyc)
    figure('Name', ttl);
    subplot(2,1,1); plot(t, X, 'LineWidth', 1.1); grid on
    xlabel('Time (ms)'); ylabel(unit); title(ttl); legend(names, 'Location','eastoutside');
    S = abs(fft(xfft))/N*2;  h = (0:N-1)'/Ncyc;       % طيف peak، محور الهارمونيك
    subplot(2,1,2); stem(h(1:Ncyc*25+1), S(1:Ncyc*25+1), 'filled'); grid on
    xlabel('Harmonic order'); ylabel(['|' names{1} '| (' unit ')']);
    title(['FFT of ' names{1}]);
end

function t = THDf(x, N, Ncyc)
    S = abs(fft(x))/N*2;
    t = 100*sqrt(sum(S(Ncyc*(2:50)+1).^2))/S(Ncyc+1);
end
figure; stem(h(1:Ncyc*25+1), Xi(1:Ncyc*25+1), 'filled'); grid on; ylim([0 1.5])
xlabel('Harmonic order'); ylabel('|I_a| (A)'); title('Zoomed FFT of I_a');
fprintf('I11 = %.2f A,  I13 = %.2f A\n', Xi(11*Ncyc+1), Xi(13*Ncyc+1));