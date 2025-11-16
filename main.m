function edge_CEC_2008_main
    tic;
    close all; clear all; clc;
    % Image loading
    filename = 'flower';
    img = double(imread([filename '.png'])) ./ 255;
    [nrow, ncol] = size(img);
    % Visibility function initialization (Equations per paper)
    for nMethod = 1:4    % Regular loop: no parallel issues!
        fprintf('Welcome to demo program of image edge detection using ant colony.\nPlease wait......\n');
        v = zeros(size(img));
        v_norm = 0;
        for rr = 1:nrow
            for cc = 1:ncol
                % Definition of clique
                temp1 = [rr-2 cc-1; rr-2 cc+1; rr-1 cc-2; rr-1 cc-1; rr-1 cc; rr-1 cc+1; rr-1 cc+2; rr cc-1];
                temp2 = [rr+2 cc+1; rr+2 cc-1; rr+1 cc+2; rr+1 cc+1; rr+1 cc; rr+1 cc-1; rr+1 cc-2; rr cc+1];
                temp0 = find(temp1(:,1)>=1 & temp1(:,1)<=nrow & temp1(:,2)>=1 & temp1(:,2)<=ncol & temp2(:,1)>=1 & temp2(:,1)<=nrow & temp2(:,2)>=1 & temp2(:,2)<=ncol);
                temp11 = temp1(temp0, :);
                temp22 = temp2(temp0, :);
                temp00 = zeros(size(temp11,1),1);
                for kk = 1:size(temp11,1)
                    temp00(kk) = abs(img(temp11(kk,1), temp11(kk,2)) - img(temp22(kk,1), temp22(kk,2)));
                end
                if size(temp11,1) == 0
                    v(rr, cc) = 0;
                    v_norm = v_norm + v(rr, cc);
                else
                    lambda = 10;
                    switch nMethod
                        case 1 %'F'
                            temp00 = lambda .* temp00;
                        case 2 %'Q'
                            temp00 = lambda .* temp00.^2;
                        case 3 %'S'
                            temp00 = sin(pi .* temp00 ./ 2 ./ lambda) + lambda .* temp00.^2;
                        case 4 %'W'
                            temp00 = sin(pi .* temp00 ./ lambda) .* pi .* temp00 ./ lambda + lambda .* temp00;
                    end
                    v(rr, cc) = sum(sum(temp00.^2));
                    v_norm = v_norm + v(rr, cc);
                end
            end
        end
        v = v ./ v_norm;  % Normalization
        v = v .* 100;
        % Pheromone function initialization
        p = 0.0001 * ones(size(img));
        % Parameter setting (per paper's Section IV)
        alpha = 1;
        beta = 0.1;
        rho = 0.1;
        phi = 0.05;
        ant_total_num = round(sqrt(nrow * ncol));
        ant_pos_idx = zeros(ant_total_num, 2);
        % Initialize the positions of ants
        rng('shuffle');
        temp = rand(ant_total_num, 2);
        ant_pos_idx(:,1) = round(1 + (nrow-1) * temp(:,1));
        ant_pos_idx(:,2) = round(1 + (ncol-1) * temp(:,2));
        search_clique_mode = '8';
        % Memory setup
        if nrow*ncol == 128*128
            A = 40;
        elseif nrow*ncol == 256*256
            A = 30;
        elseif nrow*ncol == 512*512
            A = 20;
        else
            A = 10; % fallback for unknown size
        end
        memory_length = round(rand(1) * (1.15*A - 0.85*A) + 0.85*A);
        ant_memory = zeros(ant_total_num, memory_length);
        % System setup
        if nrow*ncol == 128*128
            total_step_num = 300;
        elseif nrow*ncol == 256*256
            total_step_num = 900;
        elseif nrow*ncol == 512*512
            total_step_num = 1500;
        else
            total_step_num = 200;
        end
        total_iteration_num = 3;
        for iteration_idx = 1 : total_iteration_num
            delta_p = zeros(nrow, ncol);
            for step_idx = 1 : total_step_num
                delta_p_current = zeros(nrow, ncol);
                for ant_idx = 1 : ant_total_num
                    ant_current_row_idx = ant_pos_idx(ant_idx,1);
                    ant_current_col_idx = ant_pos_idx(ant_idx,2);
                    if search_clique_mode == '4'
                        rr1 = ant_current_row_idx;
                        cc1 = ant_current_col_idx;
                        ant_search_range_temp = [rr1-1 cc1; rr1 cc1+1; rr1+1 cc1; rr1 cc1-1];
                    elseif search_clique_mode == '8'
                        rr1 = ant_current_row_idx;
                        cc1 = ant_current_col_idx;
                        ant_search_range_temp = [rr1-1 cc1-1; rr1-1 cc1; rr1-1 cc1+1; rr1 cc1-1; rr1 cc1+1; rr1+1 cc1-1; rr1+1 cc1; rr1+1 cc1+1];
                    end
                    temp_idx = find(ant_search_range_temp(:,1)>=1 & ant_search_range_temp(:,1)<=nrow & ant_search_range_temp(:,2)>=1 & ant_search_range_temp(:,2)<=ncol);
                    ant_search_range = ant_search_range_temp(temp_idx, :);
                    ant_transit_prob_v = zeros(size(ant_search_range,1),1);
                    ant_transit_prob_p = zeros(size(ant_search_range,1),1);
                    for kk = 1:size(ant_search_range,1)
                        tmp = (ant_search_range(kk,1)-1)*ncol + ant_search_range(kk,2);
                        if isempty(find(ant_memory(ant_idx,:)==tmp, 1))
                            ant_transit_prob_v(kk) = v(ant_search_range(kk,1), ant_search_range(kk,2));
                            ant_transit_prob_p(kk) = p(ant_search_range(kk,1), ant_search_range(kk,2));
                        else
                            ant_transit_prob_v(kk) = 0;
                            ant_transit_prob_p(kk) = 0;
                        end
                    end
                    if (sum(ant_transit_prob_v)==0) || (sum(ant_transit_prob_p)==0)
                        for kk = 1:size(ant_search_range,1)
                            tmp = (ant_search_range(kk,1)-1)*ncol + ant_search_range(kk,2);
                            ant_transit_prob_v(kk) = v(ant_search_range(kk,1), ant_search_range(kk,2));
                            ant_transit_prob_p(kk) = p(ant_search_range(kk,1), ant_search_range(kk,2));
                        end
                    end
                    probs = (ant_transit_prob_v.^alpha) .* (ant_transit_prob_p.^beta);
                    probs_sum = sum(probs);
                    if probs_sum == 0
                        probs = ones(size(probs))/length(probs);
                    else
                        probs = probs / probs_sum;
                    end
                    cum_probs = cumsum(probs);
                    select_idx = find(cum_probs >= rand(1), 1);
                    ant_next_row_idx = ant_search_range(select_idx,1);
                    ant_next_col_idx = ant_search_range(select_idx,2);
                    if isempty(ant_next_row_idx)
                        ant_next_row_idx = ant_current_row_idx;
                        ant_next_col_idx = ant_current_col_idx;
                    end
                    ant_pos_idx(ant_idx,1) = ant_next_row_idx;
                    ant_pos_idx(ant_idx,2) = ant_next_col_idx;
                    delta_p_current(ant_pos_idx(ant_idx,1), ant_pos_idx(ant_idx,2)) = 1;
                    % Ant memory update
                    new_mem = (ant_pos_idx(ant_idx,1)-1)*ncol + ant_pos_idx(ant_idx,2);
                    if step_idx <= memory_length
                        ant_memory(ant_idx,step_idx) = new_mem;
                    else
                        ant_memory(ant_idx,:) = circshift(ant_memory(ant_idx,:),[0 -1]);
                        ant_memory(ant_idx,end) = new_mem;
                    end
                    % Pheromone update
                    p = ((1-rho).*p + rho.*delta_p_current.*v).*delta_p_current + p.*(abs(1-delta_p_current));
                end
                delta_p = (delta_p + (delta_p_current > 0)) > 0;
                p = (1 - phi) .* p;
            end
        end
        % Generate edge map matrix
        T = func_seperate_two_class(p);
        fprintf('Done!\n');
        imwrite(uint8(abs((p >= T) * 255)), gray(256), [filename '_edge_aco_' num2str(nMethod) '.bmp'], 'bmp');
    end
    toc;
end

function level = func_seperate_two_class(I)
    I = I(:);
    [counts, N] = hist(I, 256);
    i = 1;
    mu = cumsum(counts);
    T(i) = (sum(N .* counts)) / mu(end);
    mu2 = cumsum(counts(N <= T(i)));
    MBT = sum(N(N <= T(i)) .* counts(N <= T(i))) / mu2(end);
    mu3 = cumsum(counts(N > T(i)));
    MAT = sum(N(N > T(i)) .* counts(N > T(i))) / mu3(end);
    i = i + 1;
    T(i) = (MAT + MBT) / 2;
    Threshold = T(i);
    while abs(T(i) - T(i-1)) >= 1
        mu2 = cumsum(counts(N <= T(i)));
        MBT = sum(N(N <= T(i)) .* counts(N <= T(i))) / mu2(end);
        mu3 = cumsum(counts(N > T(i)));
        MAT = sum(N(N > T(i)) .* counts(N > T(i))) / mu3(end);
        i = i + 1;
        T(i) = (MAT + MBT) / 2;
        Threshold = T(i);
    end
    level = Threshold;
end
