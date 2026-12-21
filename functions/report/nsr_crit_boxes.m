function html = nsr_crit_boxes(items, checked, applied, prefix)
% NSR_CRIT_BOXES  Tick boxes that show or hide report groups.
%
%   html = nsr_crit_boxes(items, checked, applied, prefix)
%
% Each box carries data-show="<prefix><key>"; report_scripts.common() shows or
% hides the element with the matching data-group.
%
% Inputs:
%   items    struct array with fields key and label (label may hold HTML)
%   checked  cell of keys ticked when the report opens
%   applied  key marked 'applied' ('' for none)
%   prefix   group-id prefix, e.g. 'th-' (thermal criteria) or 'o-' (other metrics)
%
% See also: NSR_CRITERIA, REPORT_SCRIPTS
    html = '<div class="crit-boxes">';
    for i = 1:numel(items)
        k = items(i).key;
        cls = ''; tag = ''; chk = '';
        if strcmp(k, applied)
            cls = ' applied'; tag = ' <span class="crit-tag">applied</span>';
        end
        if any(strcmp(k, checked)); chk = ' checked'; end
        html = [html sprintf('<label class="crit-box%s"><input type="checkbox" data-show="%s%s"%s><span>%s</span>%s</label>', ...
            cls, prefix, k, chk, items(i).label, tag)]; %#ok<AGROW>
    end
    html = [html '</div>'];
end
