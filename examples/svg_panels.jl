module SVGPanels

using Printf
using PortEmbedCertificates: VerificationError

export panel

_xml(s) = replace(string(s), "&"=>"&amp;", "<"=>"&lt;", ">"=>"&gt;", "\""=>"&quot;")

# Normalize the example drivers' palette without changing their plotting API.
const _PALETTE = Dict(
    "#111827"=>"#202a35", "#2563eb"=>"#28658f", "#bfdbfe"=>"#d7e6f0",
    "#d97706"=>"#a56725", "#9333ea"=>"#816391", "#fde68a"=>"#f0dfb9",
    "#64748b"=>"#6e7c89", "#9ca3af"=>"#89939d", "#cbd5e1"=>"#d3d9df")
_color(color) = get(_PALETTE, lowercase(string(color)), string(color))
_dash(dash) = dash == "6 4" ? "7 4" : dash

function _styles(io)
    print(io, """<style>
    svg text{font-family:"Helvetica Neue",Helvetica,Arial,"Liberation Sans",sans-serif;fill:#34404c}
    .pec-title{font-size:17px;font-weight:600;fill:#202a35}
    .pec-legend,.pec-axis-label{font-size:13px;font-weight:400}
    .pec-tick{font-size:13px;font-variant-numeric:tabular-nums;fill:#53616e}
    .pec-caption{font-size:12px;font-weight:400;fill:#596674}
    .pec-status{font-size:12px;font-weight:600;fill:#35566e}
    .pec-status-unavailable{fill:#805422}
    .pec-status-diagnostic{fill:#596674}
    .pec-grid{fill:none;stroke:#e7ecf0;stroke-width:.7}
    .pec-zero{stroke:#cbd4dc;stroke-width:.9}
    .pec-axis{fill:none;stroke:#82909d;stroke-width:.9}
    </style>""")
end

# Conservative Helvetica-like advances keep annotations inside fixed-size panels.
function _text_width(text, size)
    size * sum(c == ' ' ? .29 : c in "ilI.,:;'!|[]" ? .28 :
        c in "mwMW@%" ? .9 : isuppercase(c) ? .69 : .56 for c in text; init=0.)
end

function _wrap_text(text, width, size)
    lines = String[]
    current = ""
    for word in split(string(text))
        candidate = isempty(current) ? String(word) : current * " " * word
        if !isempty(current) && _text_width(candidate, size) > width
            push!(lines, current)
            current = String(word)
        else
            current = candidate
        end
    end
    push!(lines, current)
    lines
end

function _text_lines(io, lines, x, y, spacing, class)
    print(io, "<text class=\"$class\">")
    for (i, text) in enumerate(lines)
        print(io, "<tspan x=\"$x\" y=\"$(y+(i-1)*spacing)\">", _xml(text), "</tspan>")
    end
    print(io, "</text>")
end

function _ticks(limits)
    lo, hi = Float64.(limits)
    raw_step = (hi-lo)/4
    magnitude = 10. ^ floor(log10(raw_step))
    choices = (1., 2., 2.5, 5., 10.)
    step = magnitude * choices[argmin(abs.(log.(choices ./ (raw_step/magnitude))))]
    rounding = 8eps(max(abs(lo/step),abs(hi/step),1.))
    ticks = [a*step for a in ceil(Int,lo/step-rounding):floor(Int,hi/step+rounding)]
    scale = max(abs(lo),abs(hi))
    exponent = scale >= 1e4 || 0 < scale < 1e-3 ? floor(Int,log10(scale)) : 0
    label(a) = replace(@sprintf("%.5g", (abs(a) < step*1e-8 ? 0. : a)/10. ^ exponent),
        "-"=>"−")
    (; values=ticks, exponent, label)
end

function _multiplier(io, exponent, x, y; anchor="start")
    exponent == 0 && return
    print(io, "<text class=\"pec-tick\" x=\"$x\" y=\"$y\" text-anchor=\"$anchor\">",
        "×10<tspan baseline-shift=\"super\" font-size=\"9\">$exponent</tspan></text>")
end

function panel(io, x, y, width, height; title, xlabel, ylabel, xlim, ylim, status, caption,
        truth_label="True response",estimate_label="Estimated response")
    title_lines = _wrap_text(title,width-36,17)
    status_lines = _wrap_text(status,width-58,12)
    caption_lines = _wrap_text(caption,width-36,12)
    xticks, yticks = _ticks(xlim), _ticks(ylim)
    title_extra = 20*(length(title_lines)-1)
    status_extra = 15*max(0,length(status_lines)-2)
    bottom = 80+15*max(0,length(caption_lines)-2)
    left, top = x+76, y+101+title_extra+status_extra+(yticks.exponent == 0 ? 0 : 8)
    w, h = width-98, height-(top-y)-bottom
    xp(v) = left + w * (v-xlim[1]) / (xlim[2]-xlim[1])
    yp(v) = top + h * (ylim[2]-v) / (ylim[2]-ylim[1])
    clip = "panel-$x-$y"
    _styles(io)
    print(io,"<defs><clipPath id=\"$clip\"><rect x=\"$left\" y=\"$top\" width=\"$w\" height=\"$h\"/></clipPath></defs>")
    _text_lines(io,title_lines,x+18,y+21,20,"pec-title")
    legend_y = y+43+title_extra
    second = left+max(178,_text_width(string(truth_label),13)+62)
    print(io, "<path d=\"M$left $(legend_y-4) h28\" fill=\"none\" stroke=\"",
        _color("#111827"), "\" stroke-width=\"2.6\"/>",
        "<text class=\"pec-legend\" x=\"$(left+36)\" y=\"$legend_y\">",_xml(truth_label),"</text>",
        "<path d=\"M$second $(legend_y-4) h28\" fill=\"none\" stroke=\"",
        _color("#2563eb"), "\" stroke-width=\"1.8\" stroke-dasharray=\"7 4\"/>",
        "<text class=\"pec-legend\" x=\"$(second+36)\" y=\"$legend_y\">",_xml(estimate_label),"</text>")
    unavailable = occursin(r"(?i)NO FINITE|UNAVAILABLE|INCONCLUSIVE|NOT TRUSTED",string(status))
    diagnostic = occursin(r"(?i)DIAGNOSTIC",string(status))
    status_class = unavailable ? "pec-status pec-status-unavailable" :
        diagnostic ? "pec-status pec-status-diagnostic" : "pec-status"
    status_fill = unavailable ? "#faf4e9" : diagnostic ? "#f3f5f6" : "#f0f5f8"
    status_accent = unavailable ? "#ad844e" : diagnostic ? "#a4afb8" : "#7997ad"
    badge_y = y+53+title_extra
    print(io, "<rect x=\"$(x+18)\" y=\"$badge_y\" width=\"$(width-36)\" ",
        "height=\"$(34+status_extra)\" rx=\"3\" fill=\"$status_fill\"/>",
        "<path d=\"M$(x+19) $(badge_y+5) v$(24+status_extra)\" ",
        "stroke=\"$status_accent\" stroke-width=\"2\"/>")
    _text_lines(io,status_lines,x+28,y+65+title_extra+(length(status_lines)==1 ? 7 : 0),
        15,status_class)
    _text_lines(io,caption_lines,x+18,y+height-5-15*(length(caption_lines)-1),15,"pec-caption")
    for a in xticks.values
        xx = xp(a)
        print(io, "<path d=\"M$xx $top v$h\" class=\"pec-grid\"/>",
            "<path d=\"M$xx $(top+h) v4\" class=\"pec-axis\"/>",
            "<text class=\"pec-tick\" x=\"$xx\" y=\"$(top+h+19)\" text-anchor=\"middle\">",
            xticks.label(a), "</text>")
    end
    for a in yticks.values
        yy = yp(a)
        grid_class = iszero(a) ? "pec-grid pec-zero" : "pec-grid"
        print(io, "<path d=\"M$left $yy h$w\" class=\"$grid_class\"/>",
            "<path d=\"M$left $yy h-4\" class=\"pec-axis\"/>",
            "<text class=\"pec-tick\" x=\"$(left-9)\" y=\"$(yy+4)\" text-anchor=\"end\">",
            yticks.label(a), "</text>")
    end
    _multiplier(io,yticks.exponent,left,top-7)
    _multiplier(io,xticks.exponent,left+w,top+h+35;anchor="end")
    print(io, "<path d=\"M$left $top v$h h$w\" class=\"pec-axis\"/>",
        "<text class=\"pec-axis-label\" x=\"$(left+w/2)\" y=\"$(top+h+41)\" text-anchor=\"middle\">",
        _xml(xlabel), "</text><text class=\"pec-axis-label\" transform=\"translate($(x+17),$(top+h/2)) rotate(-90)\" ",
        "text-anchor=\"middle\">", _xml(ylabel), "</text>")
    function line(xs, ys, color; dash="", stroke=1.6)
        points = join((@sprintf("%.3f,%.3f", xp(a), yp(b)) for (a,b) in zip(xs,ys)), " ")
        # Estimated curves remain dashed even when a caller omits their dash style.
        style = isempty(dash) && _color(color) == _color("#2563eb") ? "7 4" : _dash(dash)
        print(io, "<polyline points=\"$points\" fill=\"none\" stroke=\"",_xml(_color(color)),"\" ",
            "stroke-width=\"$stroke\" stroke-dasharray=\"",_xml(style),"\" ",
            "stroke-linejoin=\"round\" stroke-linecap=\"round\" clip-path=\"url(#$clip)\"/>")
    end
    function band(xs, lower, upper, color)
        all(isfinite, lower) && all(isfinite, upper) ||
            throw(VerificationError("plot band is nonfinite; no finite envelope can be displayed"))
        # Use the supplied rigorous endpoints unchanged, never a signal/tolerance envelope.
        points = [@sprintf("%.3f,%.3f",xp(a),yp(b)) for (a,b) in zip(xs,upper)]
        append!(points, [@sprintf("%.3f,%.3f",xp(a),yp(b))
            for (a,b) in reverse(collect(zip(xs,lower)))])
        print(io,"<polygon points=\"",join(points," "),"\" fill=\"",_xml(_color(color)),"\" ",
            "fill-opacity=\".85\" stroke=\"none\" clip-path=\"url(#$clip)\"/>")
    end
    function dots(xs,ys,color;radius=1.8)
        for (a,b) in zip(xs,ys)
            print(io,"<circle cx=\"",@sprintf("%.3f",xp(a)),"\" cy=\"",
                @sprintf("%.3f",yp(b)),"\" r=\"$radius\" fill=\"",_xml(_color(color)),"\" ",
                "stroke=\"white\" stroke-width=\".45\" clip-path=\"url(#$clip)\"/>")
        end
    end
    (; xp, yp, line, band, dots, left, top, w, h)
end

end
