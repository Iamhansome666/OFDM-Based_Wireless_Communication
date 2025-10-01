clear;
clc;
close all;

%% 設定參數
fs = 10e6;                    % 取樣率 (10 MHz)
fft_size = 64;                % FFT 大小
cp_size = 16;                 % 循環前綴長度
M = 16;                        % 4-QAM 調變
%num_ofdm_symbols = 5;         % OFDM 符號數量
num_ofdm_symbols = 100;
center_frequency = 910e6;     % 中心頻率 (1850 MHz)
tx_gain = 10;                 % 發射增益
rx_gain = 10;                 % 接收增益

%% 生成 STS 與 LTS
S = sqrt(13/6) * [0, 0, 0, 0, 0, 0, 0, 0, 1+1j, 0, 0, 0, -1-1j, 0, 0, 0, ...
                  1+1j, 0, 0, 0, -1-1j, 0, 0, 0, -1-1j, 0, 0, 0, 1+1j, 0, ...
                  0, 0, 0, 0, 0, 0, -1-1j, 0, 0, 0, -1-1j, 0, 0, 0, 1+1j, ...
                  0, 0, 0, 1+1j, 0, 0, 0, 1+1j, 0, 0, 0, 1+1j, 0, 0, 0, ...
                  0, 0, 0, 0];
STS = ifft(S,64);
sts = repmat(STS(1:16), 1, 10);

L = [1, 1, 1, 1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1, ...
     1, 1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1, 1, 1, 0,...
     1, 1, -1, -1, 1, 1, -1, 1, -1, 1, -1, -1, -1, -1, -1, ...
     1, 1, -1, -1, 1, -1, 1, -1, 1, 1, 1, 1, 1, 1, 1, 1];
LTS = ifft(L,64);
lts_with_cp = [LTS(end-cp_size+1:end), LTS, LTS];

%% 生成 OFDM 數據
num_bits = fft_size * log2(M) * num_ofdm_symbols;
tx_bits = randi([0, 1], num_bits, 1);
tx_symbols = qammod(tx_bits, M, 'InputType', 'bit', 'UnitAveragePower', true);
tx_symbols_reshaped = reshape(tx_symbols, fft_size, num_ofdm_symbols);
tx_ofdm = ifft(tx_symbols_reshaped);
tx_ofdm_with_cp = [tx_ofdm(end-cp_size+1:end, :); tx_ofdm];
tx_ofdm_with_cp = tx_ofdm_with_cp(:).';


% 將 STS、LTS 與數據組合成訊框
frame = [zeros(1,100),sts, lts_with_cp, tx_ofdm_with_cp,zeros(1,100)];

data = repmat(frame.',5,1);
%% 配置 USRP 發射器與接收器
tx = comm.SDRuTransmitter(...
    'Platform', "N200/N210/USRP2", ...
    'IPAddress', '192.168.10.2', ...
    'CenterFrequency', center_frequency, ...
    'Gain', tx_gain);

rx = comm.SDRuReceiver(...
    'Platform', "N200/N210/USRP2", ...
    'IPAddress', '192.168.20.2', ...
    'CenterFrequency', center_frequency, ...
    'Gain', rx_gain, ...
    'SamplesPerFrame', length(data), ...
    'OutputDataType', 'double');

cleanupRadio = onCleanup(@()release(tx));
cleanupRadio = onCleanup(@()release(rx));
cleanupTx =  onCleanup(@()release(tx));
cleanupRx = onCleanup(@()release(rx));

%% 發射與接收
sts_match_filter = conj(fliplr(sts)) ;
flag = 0;
count = 0;
stable_count = 0; % 記錄連續正確檢測的幀數
required_stable_count = 50; % 設定需要的穩定幀數

while flag == 0
    % 傳送資料
    tx(data);

    % 接收資料
    [rcvdSignal, ~, toverflow] = step(rx);

    % 計算 STS 的相關性
    conjugated_signal = conv(real(rcvdSignal), sts_match_filter, 'same');
    [~, max_index] = max(abs(conjugated_signal)); % 找到相關性峰值和索引位置

   
    % 判斷條件
    if max_index > length(sts)/2+100 && max(abs(rcvdSignal)) > 0.05
        % 檢查連續正確的幀數
        start = max_index - length(sts)/2 + 1;
        stable_count = stable_count + 1;
        if stable_count >= required_stable_count && start < 30000
            disp('Frame successfully detected!');
            flag = 1; % 結束迴圈
        end
    else
        % 如果檢測不穩定，重置穩定計數器
        stable_count = 0;
    end

    count = count + 1;

    % 可加入 Timeout 防止無限迴圈
    if count > 500
        error('Timeout: Failed to detect a valid frame.');
    end
end
%%
display_signal=rcvdSignal(start:start + length(frame) - 201);
time_frame=(0:length(display_signal)-1) / fs * 1e6;
figure;  
plot(time_frame', real(display_signal), '-k','LineWidth', 1.05);
xlabel('Time (\mus)');
ylabel('Amplitude');
title('A. Received frame in time domain');
grid on;

% Mark STS, LTS, and data portions on the plot
hold on;
xline((length(sts)) / fs * 1e6, '--r', 'STS End','LineWidth', 1.2);  % End of STS
xline((length(sts) + length(lts_with_cp)) / fs * 1e6, '--b', 'LTS End','LineWidth', 1.2);  % End of LTS
xline(length(time_frame) / fs * 1e6, '--m', 'data End','LineWidth', 1.2);
legend('Frame', 'STS End', 'LTS End','data End');
%% B.
received_OFDM = display_signal(length(sts)+length(lts_with_cp)+1:end);
rx_with_cp = reshape(received_OFDM, fft_size + cp_size, []);
rx_frames = rx_with_cp(cp_size+1:end, :);           % Remove CP
rx_fft = fft(rx_frames);                            % FFT for OFDM

% LTS for channel estimation
rx_lts = display_signal(length(sts)+cp_size+1:length(sts)+cp_size+length(LTS));
rx_lts_fft = fft(rx_lts,fft_size);
rx_lts_2 = display_signal(length(sts)+cp_size+1+length(LTS):length(sts)+cp_size+2*length(LTS));

channel_estimation = rx_lts_fft ./ L.';               %  channel
rx_equalized = rx_fft ./ channel_estimation;          % Equalize

magnitude = abs(channel_estimation); % Magnitude
phase = angle(channel_estimation);   % Phase (in radians)

% Plot the magnitude
figure;
subplot(2, 1, 1); % Create subplot (2 rows, 1 column, first plot)
stem(magnitude, 'LineWidth', 1.5); % Use stem for better visualization of discrete channels
title('Magnitude of Equalization Constant');
xlabel('Channel Index');
ylabel('Magnitude');
grid on;
        
% Plot the phase
subplot(2, 1, 2); % Second plot
stem(phase, 'LineWidth', 1.5);
title('Phase of Equalization Constant');
xlabel('Channel Index');
ylabel('Phase (radians)');
grid on;



% STS CFO estimation
rx_sts = display_signal(1:16);
rx_sts_2 = display_signal(17:32);

p_k = conj(rx_sts.') * (rx_sts_2);
phase_diff = atan(imag(p_k)/real(p_k));  % 相鄰符號相位差
T_ofdm = 16 / fs;  % OFDM 符號時間
cfo_estimated_sts = phase_diff / (2 * pi * T_ofdm);


%LTS CFO estimation
rx_lts_correction = rx_lts.' .* exp(1j * 2 * pi * -cfo_estimated_sts * (1:64) / fs);
rx_lts_2_correction = rx_lts_2.' .* exp(1j * 2 * pi * -cfo_estimated_sts * (65:128) / fs);

p_k_lts = conj(rx_lts_correction) * (rx_lts_2_correction.');
phase_diff_lts = atan(imag(p_k_lts)/real(p_k_lts));  % 相鄰符號相位差
cfo_estimated_lts = phase_diff_lts / (2 * pi * 64/fs);

cfo_estimated = cfo_estimated_sts + cfo_estimated_lts;


% Correcting OFDM with CFO
rx_correction =  received_OFDM.' .* exp(1j * 2 * pi * -cfo_estimated *  (128:length(received_OFDM)-1+128)/ fs);
rx_correction_with_cp = reshape(rx_correction, fft_size + cp_size, []);
rx_correction_frames = rx_correction_with_cp(cp_size+1:end, :);           % Remove CP
rx_correction_fft = fft(rx_correction_frames,fft_size); 

% Channel estimation with CFO 
rx_lts_correction_0 = rx_lts.' .* exp(1j * 2 * pi * -cfo_estimated * (1:64) / fs);
rx_lts_correction = fft(rx_lts_correction_0,fft_size);
channel_estimation_correction = rx_lts_correction ./ L;               %  channel
rx_equalized_correction = rx_correction_fft ./ channel_estimation_correction.';          % Equalize

    
% Plot constellation (C)
figure;
subplot(1, 2, 1);
scatter(real(rx_correction_fft(:)), imag(rx_correction_fft(:)), '.');
title('Constellation Before Equalization(25ppm)');
xlabel('In-Phase');
ylabel('Quadrature');
grid on;

subplot(1, 2, 2);
scatter(real(rx_equalized_correction(:)), imag(rx_equalized_correction(:)), '.');
title('Constellation After Equalization(25ppm)');
xlabel('In-Phase');
ylabel('Quadrature');
grid on;


rx_bits = qamdemod(rx_correction_fft(:), M, 'OutputType', 'bit', 'UnitAveragePower', true);
bit_errors = sum(rx_bits ~= tx_bits);
ber = bit_errors / num_bits;
fprintf('BER without equalization : %f\n', ber);

        
% Calculate Bit Error Rate (BER)
rx_bits = qamdemod(rx_equalized_correction(:), M, 'OutputType', 'bit', 'UnitAveragePower', true);
bit_errors = sum(rx_bits ~= tx_bits);
ber = bit_errors / num_bits;
fprintf('BER with equalization: %f\n', ber);
%%
cleanupRadio = onCleanup(@()release(tx));
cleanupRadio = onCleanup(@()release(rx));
cleanupTx =  onCleanup(@()release(tx));
cleanupRx = onCleanup(@()release(rx));