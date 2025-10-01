clear;
clc;
close all;

%% 設定參數
fs = 10e6;                    % 取樣率 (10 MHz)
fft_size = 64;                % FFT 大小
cp_size = 16;                 % 循環前綴長度
M = 4;                        % 4-QAM 調變
% M = 16;                     % 16-QAM
num_ofdm_symbols = 100;
center_frequency = 910e6;     % 中心頻率 (1850 MHz)
tx_gain = 10;                 % 發射增益
rx_gain = 10;                 % 接收增益

power_factor = [0.01, 0.05, 0.1, 0.5, 1];
ber_results = zeros(1, length(power_factor));
snr_results = zeros(1, length(power_factor));
num_iterations = 100;          % 每個功率下的傳輸次數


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
    'CenterFrequency', center_frequency,...
    'Gain',tx_gain);

rx = comm.SDRuReceiver(...
    'Platform', "N200/N210/USRP2", ...
    'IPAddress', '192.168.10.2', ...
    'CenterFrequency', center_frequency, ...
    'Gain', rx_gain, ...
    'SamplesPerFrame', length(data), ...
    'OutputDataType', 'double');

cleanupRadio = onCleanup(@()release(tx));
cleanupRadio = onCleanup(@()release(rx));
cleanupTx =  onCleanup(@()release(tx));
cleanupRx = onCleanup(@()release(rx));


for idx = 1:length(power_factor)
    total_bit_errors = 0;
    total_bits_transmitted = 0;
    total_snr = 0;
    data = power_factor(idx)*repmat(frame.',5,1);
    %% 發射與接收
    for i = 1:num_iterations
        sts_match_filter = conj(fliplr(sts)) ;
        flag = 0;
        count = 0;
        stable_count = 0; % 記錄連續正確檢測的幀數
        required_stable_count = 7; % 設定需要的穩定幀數
        while flag == 0 
            % 傳送資料
            tx(data);
            pause(0.3);
            % 接收資料
            [rcvdSignal, ~, toverflow] = step(rx);
        
            % 計算 STS 的相關性
            conjugated_signal = conv(real(rcvdSignal), sts_match_filter, 'same');
            [~, max_index] = max(abs(conjugated_signal)); % 找到相關性峰值和索引位置
        
            % 判斷條件
            if max_index > length(sts)/2+100 && max(abs(rcvdSignal)) > 0.05*power_factor(idx)
                % 檢查連續正確的幀數
                start = max_index - length(sts)/2 + 1;
                stable_count = stable_count + 1;
                if stable_count >= required_stable_count && start < 30000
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
        display_signal=rcvdSignal(start:start + length(frame) - 201);
        
        rx_with_cp = reshape(display_signal(length(sts)+length(lts_with_cp)+1:end), fft_size + cp_size, []);
        rx_frames = rx_with_cp(cp_size+1:end, :);           % Remove CP
        rx_fft = fft(rx_frames);                            % FFT for OFDM
        
        % LTS for channel estimation
        rx_lts = display_signal(length(sts)+1:length(sts)+length(lts_with_cp));
        rx_lts_cp_removed = rx_lts(cp_size+1:end);    
        rx_lts_fft = fft(rx_lts_cp_removed,fft_size);
       
        channel_estimation = rx_lts_fft ./ L.';               % channel
        rx_equalized = rx_fft ./ channel_estimation;          % Equalize
        signal_power = mean(abs(rx_fft(:)).^2); % 每個子載波的信號功率
        received_zeros = rcvdSignal(start-100:start-1);
        noise_power = mean(abs(received_zeros).^2);
        
        %fprintf('Signal power: %.6f\n', signal_power);

        snr = signal_power / noise_power;     
        total_snr = total_snr + 10 * log10(snr);
        
        rx_bits = qamdemod(rx_equalized(:), M, 'OutputType', 'bit', 'UnitAveragePower', true);
        bit_errors = sum(rx_bits ~= tx_bits);
        total_bit_errors = total_bit_errors + bit_errors;
        total_bits_transmitted = total_bits_transmitted + num_bits;
        b = bit_errors/num_bits;
        fprintf('Bit Error Rate (BER): %.6f\n', b);
    end
    ber_results(idx) = total_bit_errors / total_bits_transmitted;
    snr_results(idx) = total_snr / num_iterations;
    fprintf('Gain: %d, BER: %.6f, Avg SNR: %.2f dB\n', power_factor(idx), ber_results(idx), snr_results(idx));
end
figure;
semilogy(snr_results, ber_results, '-o', 'LineWidth', 1.5);
xlabel('SNR (dB)');
ylabel('BER');
title('BER vs SNR for 4-QAM');             % 4 or 16 QAM
grid on;


cleanupRadio = onCleanup(@()release(tx));
cleanupRadio = onCleanup(@()release(rx));
cleanupTx =  onCleanup(@()release(tx));
cleanupRx = onCleanup(@()release(rx));