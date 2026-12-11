function hasil = EAS_Identifikasi
% EAS Identifikasi Sistem | M Muntaha | 6009252003 | Teknik Fisika ITS
% Buka file ini di MATLAB dengan System Identification Toolbox, lalu klik Run.
% Data: https://www.mathworks.com/help/ident/ug/estimating-simple-models-from-real-laboratory-process-data.html
if nargin == 0, tampilkanGrafik = true; end

%% Data pengering PT326: masukan pemanas dan keluaran termokopel (volt)
if isempty(which('iddata'))
    error('Fungsi iddata memerlukan System Identification Toolbox.');
end
lokasi = which('dryer2.mat');
if isempty(lokasi)  % Beberapa instalasi tidak menyertakan berkas contoh.
    lokasi = [tempname '.mat'];
    url = 'https://globec.whoi.edu/data/matlabr14sp2/toolbox/ident/ident/dryer2.mat';
    websave(lokasi, url);
    hapusSalinan = onCleanup(@() delete(lokasi)); %#ok<NASGU>
end
d = load(lokasi, 'y2', 'u2');
Ts = 0.08;
z = iddata(d.y2(:), d.u2(:), Ts);
y = z.OutputData;
u = z.InputData;
if iscell(y), y = y{1}; u = u{1}; end  % Satu eksperimen.
assert(numel(y) == 1000 && numel(u) == 1000 && all(isfinite([u; y])), ...
    'Data PT326 harus berisi 1.000 pasangan pengukuran yang valid.');

%% Pilih orde pada validasi, lalu uji kedua model pada 200 sampel terakhir
validasi = (601:800)';
uji = (801:1000)';
[nk, nb, na] = ndgrid(1:5, 1:3, 1:3);
kandidat = [na(:), nb(:), nk(:)];  % 45 kombinasi [na nb nk] per model.
nama = {'ARX','NARX'};
fit = @(aktual, pred) 100 * (1 - norm(aktual-pred) / norm(aktual-mean(aktual)));

for f = 1:2
    bilinear = (f == 2);
    skor = zeros(size(kandidat,1),1);
    for i = 1:size(kandidat,1)
        m = estimasi(u(1:600), y(1:600), kandidat(i,:), bilinear);
        [~, simulasi] = prediksi(m, u, y, validasi);
        skor(i) = fit(y(validasi), simulasi);
    end
    skor(~isfinite(skor)) = -Inf;
    [fitValidasi, terbaik] = max(skor);
    assert(isfinite(fitValidasi), 'Semua kandidat gagal pada validasi.');
    m = estimasi(u(1:800), y(1:800), kandidat(terbaik,:), bilinear);
    [satu, simulasi] = prediksi(m, u, y, uji);
    m.nama = nama{f};
    m.fitValidasi = fitValidasi;
    m.fitUji = [fit(y(uji),satu), fit(y(uji),simulasi)];
    m.rmse_mV = 1000 * sqrt(mean((y(uji)-[satu, simulasi]).^2, 1));
    m.satuLangkah = satu;
    m.simulasi = simulasi;
    residu = y(uji)-satu;
    residu = residu-mean(residu);
    m.acf = zeros(20,1);
    for lag = 1:20
        m.acf(lag) = (residu(1+lag:end)' * residu(1:end-lag)) / (residu' * residu);
    end
    hasil(f) = m; %#ok<AGROW>
end

%% Ringkasan di Command Window dan satu jendela grafik
fprintf('\nUji sampel 801-1000. Kolom metrik berurutan: satu langkah, simulasi bebas.\n');
fprintf('Model   [na nb nk]   FIT validasi      FIT uji (%%)        RMSE uji (mV)\n');
for m = hasil
    fprintf('%-6s  [%d %d %d]       %7.3f%%      %7.3f %7.3f       %6.2f %6.2f\n', ...
        m.nama, m.orde, m.fitValidasi, m.fitUji, m.rmse_mV);
end
fprintf('\nModel berpusat pada y0 = %.6f V dan u0 = %.6f V.\n', hasil(1).y0, hasil(1).u0);
fprintf('Urutan koefisien: konstanta, lag keluaran, lag masukan, lalu interaksi khusus NARX.\n');
for m = hasil
    fprintf('%s koefisien:', m.nama); fprintf(' %+.6f', m.theta);
    fprintf('   ACF residu lag 1 = %.3f\n', m.acf(1));
end
if ~tampilkanGrafik, return; end
t = (uji-1)*Ts;
hijau = [0 0.46 0.46]; jingga = [0.75 0.29 0.12];
figure('Name','PT326 | Hasil identifikasi','Color','w', ...
    'Units','pixels','Position',[60 60 940 660], 'DefaultAxesFontSize',10);
subplot(3,1,1);
plot(t,y(uji),'k-','LineWidth',1.4); hold on;
plot(t,hasil(1).simulasi,'Color',hijau,'LineWidth',1.3);
plot(t(1:10:end),hasil(2).simulasi(1:10:end),'o','Color',jingga,'MarkerSize',4);
grid on; xlim([t(1) t(end)]); ylabel('Termokopel (V)'); title('Simulasi pada 200 sampel uji');
legend('Terukur','ARX','NARX (tiap 10 sampel)','Location','northeast');
subplot(3,1,2);
plot(t,1000*(hasil(2).simulasi-hasil(1).simulasi),'Color',hijau,'LineWidth',1.2); grid on;
xlim([t(1) t(end)]); ylabel('Selisih (mV)'); xlabel('Waktu (s)'); title('Simulasi NARX dikurangi ARX');
subplot(3,1,3);
b = bar(1:20,[hasil(1).acf, hasil(2).acf]); hold on;
set(b(1),'FaceColor',hijau); set(b(2),'FaceColor',jingga);
batas = 1.96/sqrt(numel(uji));
plot([0.5 20.5],[batas batas;-batas -batas]','k--'); grid on;
xlim([0.5 20.5]); xlabel('Lag (sampel)'); ylabel('Autokorelasi'); title('Residual prediksi satu langkah');
legend('ARX','NARX','Location','southeast');
end

function m = estimasi(u, y, orde, bilinear)
m.orde = orde; m.bilinear = bilinear;
m.u0 = mean(u); m.y0 = mean(y);
x = y-m.y0; v = u-m.u0;
k = (8:numel(y))';  % Lag maksimum 7. Semua kandidat memakai baris yang sama.
X = regresor(x, v, k, m);
m.theta = X \ x(k);  % Kuadrat terkecil.
end

function X = regresor(x, v, k, m)
na = m.orde(1); nb = m.orde(2); nk = m.orde(3);
% Bentuk setiap baris: 1, x(k-1)..x(k-na), v(k-nk)..v(k-nk-nb+1).
lagY = reshape(x(k-(1:na)), numel(k), na);
lagU = reshape(v(k-(nk:nk+nb-1)), numel(k), nb);
X = [ones(numel(k),1), lagY, lagU];
if m.bilinear, X(:,end+1) = x(k-1).*v(k-nk); end
end

function [satu, simulasi] = prediksi(m, u, y, k)
x = y-m.y0; v = u-m.u0;
satu = m.y0 + regresor(x, v, k, m)*m.theta;
% Simulasi bebas memakai pengukuran hanya sebelum awal blok.
riwayat = k(1)-m.orde(1):k(1)-1;
rekursif = nan(size(y));
rekursif(riwayat) = x(riwayat);
for i = k'
    rekursif(i) = regresor(rekursif, v, i, m)*m.theta;
end
simulasi = m.y0 + rekursif(k);
end
