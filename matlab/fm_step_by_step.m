%% FM link, step by step:  (A) plain FM   (B) pre-emphasis + de-emphasis   (C) comparison
% The SAME message and the SAME noise sample are used in both runs, so any difference
% comes only from the emphasis filters.
% Needs MATLAB R2018b or later (sgtitle). No toolboxes. Local functions are at the end of the file.
clear; close all; clc;

% Force a light plot style so the lines stay visible even if MATLAB is in dark mode
set(groot,'defaultFigureColor','w','defaultAxesColor','w','defaultAxesXColor','k','defaultAxesYColor','k', ...
    'defaultAxesGridColor',[.15 .15 .15],'defaultAxesGridAlpha',.25,'defaultTextColor','k', ...
    'defaultLegendColor','w','defaultLegendTextColor','k','defaultLegendEdgeColor',[.7 .7 .7]);

%% ------------------------------- settings -------------------------------
c.fs  = 480e3;                  % sample rate (Hz)
c.W   = 15e3;                   % message bandwidth (Hz)
c.dev = 50e3;                   % peak frequency deviation (Hz)
c.tau = 75e-6;                  % emphasis time constant (s)
CNR_DB = 20;                    % carrier-to-noise ratio in W (dB)
tones = [2e3 1.0; 12e3 0.2];    % [frequency Hz, amplitude]: low tone + weak high tone
T = 0.1;                        % duration (s)

%% ------------------------------- setup -------------------------------
N = round(c.fs*T);  c.N = N;  c.t = (0:N-1)'/c.fs;
c.f = [0:N/2-1, -N/2:-1]'*c.fs/N;  f0 = 1/(2*pi*c.tau);
rng(3);  c.noise = (randn(N,1) + 1j*randn(N,1))/sqrt(2);      % unit-power complex noise, reused in both runs
c.Hpre = 1 + 1j*2*pi*c.f*c.tau;                               % pre-emphasis  H = 1 + j2*pi*f*tau
c.Hde  = 1./c.Hpre;                                           % de-emphasis   H = 1/(1 + j2*pi*f*tau)
c.LP   = double(abs(c.f) <= c.W);                             % ideal 15 kHz low-pass
m = sin(2*pi*c.t*tones(:,1)')*tones(:,2);  mx = max(abs(m));  m = m/mx;   % message, peak = 1
c.m = m;  c.K = round(5e-3*c.fs);  K = c.K;                   % K: samples trimmed from each end when measuring

A = link(c,false,CNR_DB);   B = link(c,true,CNR_DB);
fs = c.fs;  W = c.W;  dev = c.dev;  t = c.t;
cm = [0 0 0];  cA = [.42 .45 .50];  cB = [.85 .38 .17];  cN = [.75 .22 .17];   % colours
sl = K + (1:round(2e-3*fs));  cz = K + (1:round(0.2e-3*fs));                  % 2 ms and 0.2 ms windows
rms_ = @(x) sqrt(mean(x.^2));
snr_ = @(e) 10*log10(mean(m(K+1:end-K).^2)/mean(e.^2));

%% ------------------------- Figure A: plain FM -------------------------
fa_ = figure('Name','A: plain FM','Units','normalized','Position',[0.02 0.02 0.7 0.95]);
try, theme(fa_,'light'); catch, end
sgtitle('A. Plain FM (no emphasis), step by step');
subplot(6,2,1);  tplot(c,sl,{{m,'message m(t)',cm,1.5}},'Step 1: message m(t)','amplitude');
subplot(6,2,2);  splot(c,{{m,'message',cm}},'Step 1 spectrum: two tones (2 kHz and 12 kHz)',false);
subplot(6,2,3);  tplot(c,sl,{{dev*m/1e3,'instantaneous frequency',cA,1.5}},'Step 2: FM modulator - carrier frequency follows m(t)','frequency offset (kHz)');
subplot(6,2,4);  splot(c,{{A.s,'FM signal',cA}},'Step 2 spectrum: bandwidth about 2(df+W)',true);
subplot(6,2,5);  tplot(c,cz,{{real(A.s),'transmitted Re{s}',cA,1.5},{real(A.r),'received Re{r} = s + noise',cN,1}},'Step 3: channel adds noise (0.2 ms zoom)','amplitude');
subplot(6,2,6);  splot(c,{{A.s,'before channel',cA},{A.r,'after channel (noise floor appears)',cN}},'Step 3 spectrum',true);
subplot(6,2,7);  tplot(c,sl,{{m,'original m(t)',cm,1.5},{A.d,'demodulator output',cN,.8}},'Step 4: FM demodulator output (message + noise)','amplitude');
subplot(6,2,8);  splot(c,{{A.d,'demodulator output',cN}},'Step 4 spectrum: noise RISES with frequency (~f^2)',false);
subplot(6,2,9);  tplot(c,sl,{{m,'original',cm,1.5},{A.y,'recovered (after 15 kHz low-pass)',cA,1}},'Step 5: low-pass filter -> recovered message','amplitude');
subplot(6,2,10); splot(c,{{A.y,'recovered',cA}},'Step 5 spectrum',false);
subplot(6,2,11); tplot(c,sl,{{A.e,sprintf('noise = recovered - original (RMS %.4f)',rms_(A.et)),cN,.8}},'Step 6: the noise itself','error');
subplot(6,2,12); splot(c,{{A.et,'noise spectrum',cN}},sprintf('Step 6 spectrum.  Output SNR = %.1f dB',snr_(A.et)),false);
print(fa_,'figA_plain_fm.png','-dpng','-r110');

%% --------------------- Figure B: pre-emphasis + de-emphasis ---------------------
fb_ = figure('Name','B: with emphasis','Units','normalized','Position',[0.05 0.02 0.7 0.95]);
try, theme(fb_,'light'); catch, end
sgtitle('B. FM with pre-emphasis and de-emphasis, step by step');
subplot(7,2,1);  tplot(c,sl,{{m,'message m(t)',cm,1.5}},'Step 1: same message m(t)','amplitude');
subplot(7,2,2);  splot(c,{{m,'message',cm}},'Step 1 spectrum',false);
subplot(7,2,3);  tplot(c,sl,{{m,'original m(t)',cm,1.2},{B.x,sprintf('after pre-emphasis (rescaled /%.2f)',B.g),cB,1.5}},'Step 2: PRE-EMPHASIS (just before modulator) boosts the high tone','amplitude');
subplot(7,2,4);  splot(c,{{m,'before',cm},{B.x,'after pre-emphasis',cB}},'Step 2 spectrum: 12 kHz tone lifted relative to 2 kHz',false);
subplot(7,2,5);  tplot(c,sl,{{dev*B.x/1e3,'instantaneous frequency',cB,1.5}},'Step 3: FM modulator - same peak deviation as plain FM','frequency offset (kHz)');
subplot(7,2,6);  splot(c,{{A.s,'plain FM',cA},{B.s,'with pre-emphasis',cB}},'Step 3 spectrum: bandwidth is unchanged',true);
subplot(7,2,7);  tplot(c,cz,{{real(B.s),'transmitted Re{s}',cB,1.5},{real(B.r),'received Re{r} (same noise sample)',cN,1}},'Step 4: channel adds the SAME noise (0.2 ms zoom)','amplitude');
subplot(7,2,8);  splot(c,{{B.s,'before channel',cB},{B.r,'after channel',cN}},'Step 4 spectrum',true);
subplot(7,2,9);  tplot(c,sl,{{B.x,'pre-emphasised x(t)',cB,1.5},{B.d,'demodulator output',cN,.8}},'Step 5: FM demodulator output (still pre-emphasised + noise)','amplitude');
subplot(7,2,10); splot(c,{{B.d,'demodulator output',cN}},'Step 5 spectrum: same f^2 noise, but 12 kHz tone sits higher above it',false);
subplot(7,2,11); tplot(c,sl,{{m,'original',cm,1.5},{B.y,'recovered',cB,1}},'Step 6: DE-EMPHASIS (just after demodulator) + low-pass -> recovered','amplitude');
subplot(7,2,12); splot(c,{{B.y,'recovered',cB}},'Step 6 spectrum: tones back at original level, noise cut at high f',false);
subplot(7,2,13); tplot(c,sl,{{B.e,sprintf('noise = recovered - original (RMS %.4f)',rms_(B.et)),cN,.8}},'Step 7: the noise itself','error');
subplot(7,2,14); splot(c,{{B.et,'noise spectrum',cN}},sprintf('Step 7 spectrum.  Output SNR = %.1f dB',snr_(B.et)),false);
print(fb_,'figB_with_emphasis.png','-dpng','-r110');

%% ----------------------------- Figure C: comparison -----------------------------
fc_ = figure('Name','C: comparison','Units','normalized','Position',[0.03 0.1 0.9 0.8]);
try, theme(fc_,'light'); catch, end
sgtitle('C. Comparison: plain FM vs pre-/de-emphasis (same message, same noise)');
subplot(2,3,1);  tplot(c,sl,{{A.e,sprintf('plain FM, RMS %.4f',rms_(A.et)),cA,.9},{B.e,sprintf('with emphasis, RMS %.4f',rms_(B.et)),cB,.9}},'(a) Noise in the recovered signal (time)','error');
[fa,pa] = psd(A.et,fs,4096);  [~,pb] = psd(B.et,fs,4096);
subplot(2,3,2);  hold on;  i = fa <= 15;
fill([fa(i);flipud(fa(i))],[pa(i);flipud(min(pa(i),pb(i)))],[.3 .7 .3],'FaceAlpha',.3,'EdgeColor','none','DisplayName','noise removed');
plot(fa,pa,'Color',cA,'DisplayName','plain FM');  plot(fa,pb,'Color',cB,'DisplayName','with emphasis');
xlim([0 20]);  ylim([min(pb(fa<=15))-10, max(pa)+10]);  xlabel('frequency (kHz)');  ylabel('dB');
title('(b) Noise spectrum at the output','FontSize',9);  legend('Location','southwest','FontSize',7);  grid on;
sa = [tone_snr(A.et,tones(1,1),tones(1,2),mx,fs), tone_snr(A.et,tones(2,1),tones(2,2),mx,fs), snr_(A.et)];
sb = [tone_snr(B.et,tones(1,1),tones(1,2),mx,fs), tone_snr(B.et,tones(2,1),tones(2,2),mx,fs), snr_(B.et)];
subplot(2,3,3);  bb = bar([sa' sb']);  bb(1).FaceColor = cA;  bb(2).FaceColor = cB;
set(gca,'XTickLabel',{'2 kHz (low tone)','12 kHz (high tone)','whole signal'});  ylabel('SNR (dB)');
legend('plain FM','with emphasis','FontSize',7);  title('(c) Output SNR per tone and overall','FontSize',9);  grid on;
for j = 1:3, text(j-.15,sa(j)+.6,sprintf('%.1f',sa(j)),'HorizontalAlignment','center','FontSize',8);
             text(j+.15,sb(j)+.6,sprintf('%.1f',sb(j)),'HorizontalAlignment','center','FontSize',8); end
cn = 10:2:30;  sA = zeros(size(cn));  sB = sA;
for j = 1:numel(cn), sA(j) = snr_(link(c,false,cn(j)).et);  sB(j) = snr_(link(c,true,cn(j)).et); end
subplot(2,3,4);  plot(cn,sA,'o-','Color',cA,'DisplayName','plain FM');  hold on;  plot(cn,sB,'s-','Color',cB,'DisplayName','with emphasis');
xlabel('CNR (dB)');  ylabel('output SNR (dB)');  legend('Location','northwest','FontSize',7);  grid on;  title('(d) Output SNR vs channel quality','FontSize',9);
subplot(2,3,5);  hold on;  th = 10*log10(1+(fa/(f0/1e3)).^2) - 20*log10(B.g);
plot(fa(i),(pa(i)-pb(i)),'Color',[0 .5 0],'DisplayName','measured noise reduction');
plot(fa(i),th(i),'k--','DisplayName','theory: 10log(1+(f/f0)^2) - 20log(g)');  yline(0,'Color',[.5 .5 .5],'HandleVisibility','off');
xlabel('frequency (kHz)');  ylabel('dB (plain minus emphasis)');  legend('Location','northwest','FontSize',7,'Interpreter','none');  grid on;
title('(e) How much noise de-emphasis removes, by frequency','FontSize',9);
subplot(2,3,6);  axis off;  title('(f) Summary','FontSize',9);
txt = sprintf(['%-24s %9s %9s\n%-24s %9.4f %9.4f\n%-24s %9.1f %9.1f\n%-24s %9.1f %9.1f\n%-24s %9.1f %9.1f\n%-24s %9g %9g\n%-24s %9g %9g'], ...
    '','plain FM','emphasis','Noise RMS',rms_(A.et),rms_(B.et),'Overall SNR (dB)',sa(3),sb(3),'Low tone SNR (dB)',sa(1),sb(1), ...
    'High tone SNR (dB)',sa(2),sb(2),'Peak deviation (kHz)',dev/1e3,dev/1e3,'Carson BW (kHz)',2*(dev+W)/1e3,2*(dev+W)/1e3);
text(0,.9,txt,'FontName','Courier New','FontSize',9,'VerticalAlignment','top');
print(fc_,'figC_comparison.png','-dpng','-r110');
fprintf('CNR = %g dB, deviation = %g kHz, tau = %g us, rescale factor g = %.2f\n%s\n',CNR_DB,dev/1e3,c.tau*1e6,B.g,txt);

%% ---------------------------------- local functions ----------------------------------
function o = link(c,emph,cnr_db)       % run the whole chain and keep every intermediate signal
    if emph
        raw = filt(c.m,c.Hpre);  g = max(abs(raw));  x = raw/g;       % pre-emphasis, rescale to peak 1
    else
        raw = c.m;  g = 1;  x = c.m;
    end
    s = exp(1j*2*pi*c.dev*cumsum(x)/c.fs);                            % FM modulator
    r = s + sqrt(c.fs/(c.W*10^(cnr_db/10)))*c.noise;                  % channel: add AWGN
    d = [0; angle(r(2:end).*conj(r(1:end-1)))]*c.fs/(2*pi*c.dev);  d(1) = d(2);   % FM discriminator
    if emph, yd = filt(d,c.Hde)*g;  else, yd = d;  end                % de-emphasis (undo scaling)
    y = filt(yd,c.LP);                                                % low-pass filter
    e = y - c.m;
    o = struct('raw',raw,'x',x,'g',g,'s',s,'r',r,'d',d,'y',y,'e',e,'et',e(c.K+1:end-c.K));
end

function y = filt(x,H),  y = real(ifft(fft(x).*H));  end

function tplot(c,sl,series,ttl,yl)      % time-domain plot of several signals
    hold on;
    for k = 1:numel(series)
        s = series{k};  plot(c.t(sl)*1e3,s{1}(sl),'Color',s{3},'LineWidth',s{4},'DisplayName',s{2});
    end
    title(ttl,'FontSize',9,'Interpreter','none');  xlabel('time (ms)');  ylabel(yl);
    legend('FontSize',7,'Location','northeast','Interpreter','none');  grid on;  box on;
end

function splot(c,series,ttl,rf)         % spectrum plot (dB) of several signals
    hold on;
    for k = 1:numel(series)
        s = series{k};  [fr,P] = psd(s{1},c.fs,4096);  plot(fr,P,'Color',s{3},'LineWidth',1,'DisplayName',s{2});
    end
    if rf, xlim([-150 150]); else, xlim([0 20]); xline(c.W/1e3,':','Color',[.5 .5 .5],'HandleVisibility','off'); end
    title(ttl,'FontSize',9,'Interpreter','none');  xlabel('frequency (kHz)');  ylabel('dB');
    legend('FontSize',7,'Location','northeast','Interpreter','none');  grid on;  box on;
end

function [fr,P] = psd(x,fs,L)           % simple Welch PSD (Hann window, 50% overlap), frequency in kHz, level in dB
    w = 0.5-0.5*cos(2*pi*(0:L-1)'/L);  hop = L/2;  ns = floor((numel(x)-L)/hop)+1;  P = zeros(L,1);
    for i = 1:ns,  seg = x((i-1)*hop+(1:L));  P = P + abs(fft(w.*seg(:))).^2;  end
    P = P/ns/(fs*sum(w.^2));
    if isreal(x),  k = 1:L/2+1;  fr = (k-1)'*fs/L;  P = 2*P(k);
    else,          P = fftshift(P);  fr = ((-L/2):(L/2-1))'*fs/L;  end
    fr = fr/1e3;  P = 10*log10(P+1e-20);
end

function v = tone_snr(e,fk,a,mx,fs)     % SNR of one tone: its power / noise power in a 1 kHz band around it
    n = numel(e);  E = fft(e);  fr = (0:n-1)'*fs/n;  fr(fr>fs/2) = fr(fr>fs/2)-fs;
    Pn = sum(abs(E(abs(abs(fr)-fk) <= 500)).^2)/n^2;
    v = 10*log10((a/mx)^2/2/Pn);
end
