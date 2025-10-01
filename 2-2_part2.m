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

sts_match_filter = conj(fliplr(sts)) ;
i = 0;
BER_perframe=zeros(1,100);
ber_subcarrier=zeros(fft_size,100);
%%
while i < 100
    i = i + 1;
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
    display_signal=rcvdSignal(start:start + length(frame) - 201);
    time_frame=(0:length(display_signal)-1) / fs * 1e6;

    received_OFDM = display_signal(length(sts)+length(lts_with_cp)+1:end);
    rx_with_cp = reshape(received_OFDM, fft_size + cp_size, []);
    rx_frames = rx_with_cp(cp_size+1:end, :);           % Remove CP
    rx_fft = fft(rx_frames);                            % FFT for OFDM
    
    % LTS for channel estimation
    rx_lts = display_signal(length(sts)+cp_size+1:length(sts)+cp_size+length(LTS));
    rx_lts_fft = fft(rx_lts,fft_size);
    rx_lts_2 = display_signal(length(sts)+cp_size+1+length(LTS):length(sts)+cp_size+2*length(LTS));
    
    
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
             
    % Calculate Bit Error Rate (BER)
    rx_bits = qamdemod(rx_equalized_correction(:), M, 'OutputType', 'bit', 'UnitAveragePower', true);
    bit_errors = sum(rx_bits ~= tx_bits);
    ber = bit_errors / num_bits;
    BER_perframe(i)=ber;
    fprintf('%d time BER: %f\n', i ,ber);
    for j=1:fft_size
        bits_per_carrier=log2(M) * num_ofdm_symbols; %400
        rx_bits_per_carrier=rx_bits((j-1)*bits_per_carrier+1:j*bits_per_carrier);
        tx_bits_per_carrier=tx_bits((j-1)*bits_per_carrier+1:j*bits_per_carrier);
        num_errors = sum(tx_bits_per_carrier ~= rx_bits_per_carrier);
        ber = num_errors / bits_per_carrier;
        ber_subcarrier(j,i)=ber;
     end
end

%%
figure
semilogy(1:100,BER_perframe(1, :),  '-o', 'LineWidth', 2);  
xlabel('frame number');
ylabel('Bit Error Rate (BER)');
title('BER vs frame number for 16-QAM');
grid on;
ylim([10^-6 10^0]); 


average_per_row = mean(ber_subcarrier, 2);
figure
semilogy(1:fft_size,average_per_row,  '-o', 'LineWidth', 2);  
xlabel('subcarrier index');
ylabel('Bit Error Rate (BER)');
title('BER vs subcarrier index for 16-QAM');
grid on;
ylim([10^-4 10^0]);

%%
cleanupRadio = onCleanup(@()release(tx));
cleanupRadio = onCleanup(@()release(rx));
cleanupTx =  onCleanup(@()release(tx));
cleanupRx = onCleanup(@()release(rx));