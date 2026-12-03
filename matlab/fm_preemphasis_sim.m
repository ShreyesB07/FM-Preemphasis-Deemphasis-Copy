%% Project B: FM link with pre-emphasis / de-emphasis (complex baseband)
% Chain: m(t) -> pre-emphasis -> FM mod -> AWGN -> discriminator -> de-emphasis -> LPF
% No toolboxes needed. Local functions at the end require MATLAB R2016b or later.
clear; close all; clc; rng(1);

p.fs  = 480e3;     % sample rate (Hz)
p.W   = 15e3;      % message bandwidth (Hz)
p.df  = 75e3;      % peak deviation (Hz), beta = 5
p.tau = 75e-6;     % emphasis time constant (s)
N = round(p.fs*0.2);  t = (0:N-1)'/p.fs;  f = [0:N/2-1, -N/2:-1]'*p.fs/N;

% Message: audio-like multitone with falling spectrum
tones = [1e3 1; 3e3 0.5; 6e3 0.3; 10e3 0.2; 14e3 0.12];
m = sin(2*pi*t*tones(:,1)')*tones(:,2);
m = m/max(abs(m));

snrdb = @(ref,y) 10*log10(mean(ref.^2)/mean((y-ref).^2));

%% 1. Noise-free back-to-back check
yE = link(m,p,0,true,false);   yN = link(m,p,0,false,false);
fprintf('Noise-free SNR: with emphasis %.1f dB, without %.1f dB\n', snrdb(m,yE), snrdb(m,yN));

x_pre = real(ifft(fft(m).*(1+1j*2*pi*f*p.tau)));  x_pre = x_pre/max(abs(x_pre));
k = 1:round(1e-3*p.fs);
figure(1); subplot(3,1,1); plot(t(k)*1e3,m(k)); title('Message m(t)');
subplot(3,1,2); plot(t(k)*1e3,x_pre(k)); title('Pre-emphasised (peak-normalised)');
subplot(3,1,3); plot(t(k)*1e3,m(k),t(k)*1e3,yE(k),'--'); legend('original','recovered'); xlabel('time (ms)');

%% 2. Spectra and bandwidth
[~,sN] = link(m,p,25,false,true);   [~,sE] = link(m,p,25,true,true);
figure(2);
subplot(1,2,1); [fr,PN] = welchpsd(sN,p.fs,8192); [~,PE] = welchpsd(sE,p.fs,8192);
plot(fr/1e3,10*log10(PN/max(PN)),fr/1e3,10*log10(PE/max(PE))); xlim([-150 150]); ylim([-80 3]);
legend('no emphasis','with pre-emphasis'); xlabel('kHz'); ylabel('dB'); title('FM signal spectrum'); grid on;
subplot(1,2,2); ff = (0:100:30e3)';
plot(ff/1e3,20*log10(abs(1+1j*2*pi*ff*p.tau)),ff/1e3,-20*log10(abs(1+1j*2*pi*ff*p.tau)));
legend('pre-emphasis','de-emphasis'); xlabel('kHz'); ylabel('dB'); title('Emphasis filters'); grid on;
fprintf('Carson BW = %.0f kHz | 99%% BW: no emph %.0f kHz, emph %.0f kHz\n', ...
    2*(p.df+p.W)/1e3, occbw(sN,f)/1e3, occbw(sE,f)/1e3);

%% 3. Output SNR vs CNR, with theory
cnrs = 8:2:34;  sN_ = zeros(size(cnrs));  sE_ = sN_;
for i = 1:numel(cnrs)
    for r = 1:3
        sN_(i) = sN_(i) + snrdb(m,link(m,p,cnrs(i),false,true))/3;
        sE_(i) = sE_(i) + snrdb(m,link(m,p,cnrs(i),true,true))/3;
    end
end
Pm = mean(m.^2);  thN = 10*log10(3*(p.df/p.W)^2*Pm*10.^(cnrs/10));
f0 = 1/(2*pi*p.tau);  q = p.W/f0;  I = q^3/(3*(q-atan(q)));
figure(3); plot(cnrs,sN_,'o-',cnrs,sE_,'s-',cnrs,thN,'k--',cnrs,thN+10*log10(I),'r--');
legend('simulated, no emphasis','simulated, emphasis','theory, no emphasis', ...
       sprintf('theory, emphasis (+%.1f dB bound)',10*log10(I)),'Location','northwest');
xlabel('CNR in message bandwidth (dB)'); ylabel('output SNR (dB)'); grid on;
disp(table(cnrs',sN_',sE_',(sE_-sN_)',thN','VariableNames',{'CNR','SNR_noEmph','SNR_emph','Gain','Theory'}));

%% 4. Output noise PSD (noise only, CNR = 20 dB)
[~,~,d] = link(zeros(N,1),p,20,false,true);
dd = real(ifft(fft(d)./(1+1j*2*pi*f*p.tau)));
[fr,P1] = welchpsd(d,p.fs,4096);  [~,P2] = welchpsd(dd,p.fs,4096);
figure(4); semilogy(fr/1e3,P1,fr/1e3,P2); xlim([0 30]); xline(15,':');
legend('discriminator output','after de-emphasis'); xlabel('kHz'); ylabel('noise PSD'); grid on;

%% 5. Parameter variation
devs = [15 30 50 75 100]*1e3;  a = zeros(2,numel(devs));  bw = a(1,:);
for i = 1:numel(devs)
    q2 = p; q2.df = devs(i);
    a(1,i) = snrdb(m,link(m,q2,20,false,true));  a(2,i) = snrdb(m,link(m,q2,20,true,true));
    [~,s0] = link(m,q2,0,false,false);  bw(i) = occbw(s0,f)/1e3;
end
taus = [25 50 75 100 150]*1e-6;  ts = zeros(size(taus));
for i = 1:numel(taus), q2 = p; q2.tau = taus(i); ts(i) = snrdb(m,link(m,q2,20,true,true)); end
figure(5);
subplot(1,3,1); plot(devs/1e3,a(1,:),'o-',devs/1e3,a(2,:),'s-'); legend('no emphasis','emphasis'); xlabel('\Delta f (kHz)'); ylabel('SNR (dB)'); grid on;
subplot(1,3,2); plot(devs/1e3,bw,'o-',devs/1e3,2*(devs+p.W)/1e3,'k--'); legend('measured 99% BW','Carson'); xlabel('\Delta f (kHz)'); ylabel('kHz'); grid on;
subplot(1,3,3); plot(taus*1e6,ts,'d-'); xlabel('\tau (\mus)'); ylabel('SNR (dB)'); grid on;

%% ---------------- local functions ----------------
function [y,s,d] = link(m,p,cnr,emph,noisy)
    N = numel(m);  f = [0:N/2-1, -N/2:-1]'*p.fs/N;
    if emph   % pre-emphasis, then rescale to peak 1 so deviation is unchanged
        x = real(ifft(fft(m).*(1+1j*2*pi*f*p.tau)));  g = max(abs(x));  x = x/g;
    else, x = m;  g = 1;  end
    s = exp(1j*2*pi*p.df*cumsum(x)/p.fs);                     % FM modulator
    r = s;
    if noisy                                                  % AWGN, CNR defined in W
        sig2 = p.fs/(p.W*10^(cnr/10));
        r = s + sqrt(sig2/2)*(randn(N,1)+1j*randn(N,1));
    end
    d = [0; angle(r(2:end).*conj(r(1:end-1)))]*p.fs/(2*pi*p.df);  d(1) = d(2);   % discriminator
    if emph, y = real(ifft(fft(d)./(1+1j*2*pi*f*p.tau)))*g;   % de-emphasis, undo scaling
    else,    y = d;  end
    y = real(ifft(fft(y).*double(abs(f) <= p.W)));            % 15 kHz low-pass
end

function bw = occbw(s,f)           % 99% power bandwidth
    P = abs(fftshift(fft(s))).^2;  fr = fftshift(f);  c = cumsum(P)/sum(P);
    bw = fr(find(c>=0.995,1)) - fr(find(c>=0.005,1));
end

function [fr,P] = welchpsd(x,fs,L)  % simple Welch PSD, Hann window, 50% overlap
    w = 0.5-0.5*cos(2*pi*(0:L-1)'/L);  hop = L/2;  nseg = floor((numel(x)-L)/hop)+1;
    P = zeros(L,1);
    for i = 1:nseg, seg = x((i-1)*hop+(1:L)); P = P + abs(fft(w.*seg(:))).^2; end
    P = fftshift(P/nseg);  fr = ((-L/2):(L/2-1))'*fs/L;
    if isreal(x), k = fr>=0; fr = fr(k); P = P(k); end
end
