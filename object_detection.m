function object_detection_ACO
    tic;
    close all; clear all; clc;
    filename = 'image'; % input RGB image name
    img_in = imread([filename '.jpg']);
    if ndims(img_in) == 3
        img_gray = rgb2gray(img_in);
    else
        img_gray = img_in;
    end
    img = double(imresize(img_gray, [128, 128])) ./ 255;
    [nrow, ncol] = size(img);
    for nMethod = 1:4
        fprintf('ACO object detection: kernel %d\n', nMethod);
        v = zeros(size(img));
        v_norm = 0;
        for rr = 1:nrow
            for cc = 1:ncol
                temp1 = [rr-2 cc-1; rr-2 cc+1; rr-1 cc-2; rr-1 cc-1; rr-1 cc; rr-1 cc+1; rr-1 cc+2; rr cc-1];
                temp2 = [rr+2 cc+1; rr+2 cc-1; rr+1 cc+2; rr+1 cc+1; rr+1 cc; rr+1 cc-1; rr+1 cc-2; rr cc+1];
                temp0 = find(temp1(:,1)>=1 & temp1(:,1)<=nrow & temp1(:,2)>=1 & temp1(:,2)<=ncol & ...
                             temp2(:,1)>=1 & temp2(:,1)<=nrow & temp2(:,2)>=1 & temp2(:,2)<=ncol);
                temp11 = temp1(temp0,:);
                temp22 = temp2(temp0,:);
                temp00 = zeros(size(temp11,1),1);
                for kk = 1:size(temp11,1)
                    temp00(kk) = abs(img(temp11(kk,1),temp11(kk,2)) - img(temp22(kk,1),temp22(kk,2)));
                end
                if size(temp11,1) == 0
                    v(rr, cc) = 0;
                    v_norm = v_norm + v(rr, cc);
                else
                    lambda = 10;
                    switch nMethod
                        case 1
                            temp00 = lambda .* temp00;
                        case 2
                            temp00 = lambda .* temp00.^2;
                        case 3
                            temp00 = sin(pi .* temp00 ./ 2 ./ lambda) + lambda .* temp00.^2;
                        case 4
                            temp00 = sin(pi .* temp00 ./ lambda) .* pi .* temp00 ./ lambda + lambda .* temp00;
                    end
                    v(rr, cc) = sum((temp00).^2);
                    v_norm = v_norm + v(rr, cc);
                end
            end
        end
        v = v ./ v_norm;
        v = v .* 100;
        p = 0.0001 * ones(size(img));
        alpha = 1; beta = 0.1; rho = 0.1; phi = 0.05;
        ant_total_num = round(sqrt(nrow * ncol));
        ant_pos_idx = zeros(ant_total_num, 2);
        rand('state', sum(clock));
        temp = rand(ant_total_num, 2);
        ant_pos_idx(:,1) = round(1 + (nrow-1) * temp(:,1));
        ant_pos_idx(:,2) = round(1 + (ncol-1) * temp(:,2));
        search_clique_mode = '8';
        if nrow * ncol == 128*128, A = 40;
        elseif nrow * ncol == 256*256, A = 30;
        elseif nrow * ncol == 512*512, A = 20;
        else, A = 10;
        end
        memory_length = round(rand(1) * (1.15*A - 0.85*A) + 0.85*A);
        ant_memory = zeros(ant_total_num, memory_length);
        if nrow * ncol == 128*128, total_step_num = 300;
        elseif nrow*ncol == 256*256, total_step_num = 900;
        elseif nrow*ncol == 512*512, total_step_num = 1500;
        else, total_step_num = 200;
        end
        total_iteration_num = 3;
        for iteration_idx = 1:total_iteration_num
            delta_p = zeros(nrow, ncol);
            for step_idx = 1:total_step_num
                delta_p_current = zeros(nrow, ncol);
                for ant_idx = 1:ant_total_num
                    ant_current_row_idx = ant_pos_idx(ant_idx,1);
                    ant_current_col_idx = ant_pos_idx(ant_idx,2);
                    if strcmp(search_clique_mode, '4')
                        rr_ant = ant_current_row_idx;
                        cc_ant = ant_current_col_idx;
                        ant_search_range_temp = [rr_ant-1 cc_ant; rr_ant cc_ant+1; rr_ant+1 cc_ant; rr_ant cc_ant-1];
                    else
                        rr_ant = ant_current_row_idx;
                        cc_ant = ant_current_col_idx;
                        ant_search_range_temp = [rr_ant-1 cc_ant-1; rr_ant-1 cc_ant; rr_ant-1 cc_ant+1;
                                                rr_ant cc_ant-1; rr_ant cc_ant+1;
                                                rr_ant+1 cc_ant-1; rr_ant+1 cc_ant; rr_ant+1 cc_ant+1];
                    end
                    idx_valid = find(ant_search_range_temp(:,1) >= 1 & ant_search_range_temp(:,1) <= nrow & ...
                                     ant_search_range_temp(:,2) >= 1 & ant_search_range_temp(:,2) <= ncol);
                    ant_search_range = ant_search_range_temp(idx_valid, :);
                    ant_transit_prob_v = zeros(size(ant_search_range,1), 1);
                    ant_transit_prob_p = zeros(size(ant_search_range,1), 1);
                    for kk = 1:size(ant_search_range,1)
                        memory_idx = (ant_search_range(kk,1)-1)*ncol + ant_search_range(kk,2);
                        if isempty(find(ant_memory(ant_idx,:) == memory_idx, 1))
                            ant_transit_prob_v(kk) = v(ant_search_range(kk,1), ant_search_range(kk,2));
                            ant_transit_prob_p(kk) = p(ant_search_range(kk,1), ant_search_range(kk,2));
                        else
                            ant_transit_prob_v(kk) = 0;
                            ant_transit_prob_p(kk) = 0;
                        end
                    end
                    if sum(ant_transit_prob_v) == 0 || sum(ant_transit_prob_p) == 0
                        for kk = 1:size(ant_search_range,1)
                            ant_transit_prob_v(kk) = v(ant_search_range(kk,1), ant_search_range(kk,2));
                            ant_transit_prob_p(kk) = p(ant_search_range(kk,1), ant_search_range(kk,2));
                        end
                    end
                    transit_probs = (ant_transit_prob_v .^ alpha) .* (ant_transit_prob_p .^ beta);
                    probs_sum = sum(transit_probs);
                    if probs_sum == 0
                        normalized_probs = ones(size(transit_probs)) / length(transit_probs);
                    else
                        normalized_probs = transit_probs / probs_sum;
                    end
                    cum_probs = cumsum(normalized_probs);
                    chosen_idx = find(cum_probs >= rand(1), 1);
                    ant_next_row_idx = ant_search_range(chosen_idx,1);
                    ant_next_col_idx = ant_search_range(chosen_idx,2);
                    if isempty(ant_next_row_idx)
                        ant_next_row_idx = ant_current_row_idx;
                        ant_next_col_idx = ant_current_col_idx;
                    end
                    ant_pos_idx(ant_idx,1) = ant_next_row_idx;
                    ant_pos_idx(ant_idx,2) = ant_next_col_idx;
                    delta_p_current(ant_next_row_idx, ant_next_col_idx) = 1;
                    new_memory_val = (ant_next_row_idx-1)*ncol + ant_next_col_idx;
                    if step_idx <= memory_length
                        ant_memory(ant_idx,step_idx) = new_memory_val;
                    else
                        ant_memory(ant_idx,:) = circshift(ant_memory(ant_idx,:), [0 -1]);
                        ant_memory(ant_idx,end) = new_memory_val;
                    end
                    p = ((1-rho)*p + rho*delta_p_current.*v).*delta_p_current + p.*(abs(1-delta_p_current));
                end
                delta_p = (delta_p + (delta_p_current > 0)) > 0;
                p = (1 - phi) * p;
            end
        end
        % === Improved: Combine ACO and Canny, then fill and close gaps ===
        T = func_seperate_two_class(p);
        edge_aco = (p >= T);
        edge_canny = edge(img,'canny');
        combined_edge = edge_aco | edge_canny;
        % Close edge gaps and fill interiors
        se = strel('disk',2); % morphological structuring element
        combined_closed = imclose(combined_edge, se);
        mask_filled = imfill(combined_closed, 'holes');
        mask_clean = bwareaopen(mask_filled, 20); % remove tiny components
        % Label and filter with new criteria
        [L, num_obj] = bwlabel(mask_clean);
        stats = regionprops(L, 'BoundingBox', 'Area', 'PixelIdxList', 'Solidity');
        figure('Visible','off');
        imshow(img,[]); hold on;
        found = 0;
        for i = 1:num_obj
            if stats(i).Area > 40 && stats(i).Solidity > 0.70
                rectangle('Position', stats(i).BoundingBox, 'EdgeColor', 'r', 'LineWidth', 2);
                found = found + 1;
            end
        end
        hold off;
        title(['Objects Detected (Kernel ' num2str(nMethod) '): ' num2str(found)]);
        outname = [filename '_ACO_objects_v2_' num2str(nMethod) '.png'];
        frame = getframe(gca);
        imwrite(frame2im(frame), outname);
        close;
    end
    toc;
end

function level = func_seperate_two_class(I)
    I = I(:);
    [counts, N] = hist(I, 256);
    i = 1;
    mu = cumsum(counts);
    T(i) = (sum(N .* counts))/mu(end);
    mu2 = cumsum(counts(N <= T(i)));
    MBT = sum(N(N <= T(i)) .* counts(N <= T(i))) / mu2(end);
    mu3 = cumsum(counts(N > T(i)));
    MAT = sum(N(N > T(i)) .* counts(N > T(i))) / mu3(end);
    i = i + 1;
    T(i) = (MAT + MBT) / 2;
    Threshold = T(i);
    while abs(T(i)-T(i-1)) >= 1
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
