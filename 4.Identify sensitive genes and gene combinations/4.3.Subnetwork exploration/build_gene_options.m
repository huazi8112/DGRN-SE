function gene_opts = build_gene_options(H_point_value, gene_names, maprho, Rec_time, min_count, max_count)
    mean_h = mean(H_point_value, 2);
    candidates = unique([0; mean_h; max(mean_h) + eps; 1; logspace(-20, 0, 5000)']);

    opt_cells = {};
    count_to_idx = containers.Map('KeyType', 'int32', 'ValueType', 'double');

    for thr = candidates'
        new_point = find(mean_h < thr);
        names = gene_names(new_point);

        sub_maprho = maprho(new_point, new_point);
        nonzero_rows = any(sub_maprho, 2);
        sub_maprho = sub_maprho(nonzero_rows, nonzero_rows);
        sub_rectime = Rec_time(new_point, :);
        sub_rectime = sub_rectime(nonzero_rows, :);
        pts = new_point(nonzero_rows);
        names = names(nonzero_rows);

        count = numel(names);
        if count < min_count || count > max_count
            continue;
        end

        entry = struct( ...
            'h_threshold', thr, ...
            'gene_count', count, ...
            'new_point', pts, ...
            'new_name', {names}, ...
            'new_maprho', sub_maprho, ...
            'new_Rectime', sub_rectime);

        if ~isKey(count_to_idx, int32(count))
            count_to_idx(int32(count)) = numel(opt_cells) + 1;
            opt_cells{end + 1} = entry; %#ok<AGROW>
        else
            slot = count_to_idx(int32(count));
            if thr < opt_cells{slot}.h_threshold
                opt_cells{slot} = entry;
            end
        end
    end

    if isempty(opt_cells)
        gene_opts = struct('h_threshold', {}, 'gene_count', {}, 'new_point', {}, ...
            'new_name', {}, 'new_maprho', {}, 'new_Rectime', {});
        return;
    end

    gene_opts = [opt_cells{:}];
end
