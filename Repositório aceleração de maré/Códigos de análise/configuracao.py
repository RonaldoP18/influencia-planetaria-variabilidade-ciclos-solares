"""Define os caminhos e os formatos das análises de aceleração de maré.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Caminhos relativos; dados compartilhados com o eixo Z; PDF e PNG; TIFF sem perdas, 1000 dpi nos espectros e 600 dpi nos mapas.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
from pathlib import Path
import os
import re
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.ticker import FuncFormatter
import numpy as np
from PIL import Image, ImageDraw
from matplotlib.font_manager import FontProperties
from matplotlib.transforms import Bbox
OUTPUTS = Path(__file__).resolve().parent.parent / 'Saídas'

def pasta_saida(name):
    path = OUTPUTS / name
    path.mkdir(parents=True, exist_ok=True)
    return path

def salvar_grafico(fig, path, mixed=False, tiff=True):
    traduzir_figura(fig)
    path = Path(path)
    fig.savefig(path.with_suffix('.pdf'), dpi=600, facecolor='white', metadata={'Creator': 'Análise reprodutível da aceleração de maré solar'})
    fig.savefig(path.with_suffix('.png'), dpi=200, facecolor='white')
    if tiff:
        fig.savefig(path.with_suffix('.tif'), dpi=600 if mixed else 1000, facecolor='white', pil_kwargs={'compression': 'tiff_lzw'})

def draw_peak_markers(ax, points, marker_size=4.6, gap=1.0):
    fig = ax.figure
    fig.canvas.draw()
    xy = np.array([ax.transData.transform((p['x'], p['y'])) for p in points])
    parent = list(range(len(points)))
    spacing = (marker_size + gap) * fig.dpi / 72

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i, a in enumerate(points):
        for j in range(i):
            b = points[j]
            if abs(xy[i, 0] - xy[j, 0]) < spacing and abs(xy[i, 1] - xy[j, 1]) < spacing:
                parent[root(i)] = root(j)
    groups = {}
    for i in range(len(points)):
        groups.setdefault(root(i), []).append(i)
    extent = ax.get_window_extent()
    half = (marker_size / 2 + 0.65) * fig.dpi / 72
    displayed = xy.copy()
    for ids in groups.values():
        ids = sorted(ids, key=lambda i: (xy[i, 1], i))
        desired = xy[ids, 1].copy()
        for k in range(1, len(ids)):
            desired[k] = max(desired[k], desired[k - 1] + spacing)
        desired -= np.mean(desired - xy[ids, 1])
        desired += max(0, extent.y0 + half - desired[0])
        desired -= max(0, desired[-1] - (extent.y1 - half))
        displayed[ids, 1] = desired
    boxes = []
    records = []
    for i, p in enumerate(points):
        marker_y = ax.transData.inverted().transform(displayed[i])[1]
        shift_pt = (displayed[i, 1] - xy[i, 1]) * 72 / fig.dpi
        if abs(shift_pt) > 0.05:
            ax.plot([p['x'], p['x']], [p['y'], marker_y], color=p['color'], lw=0.45, alpha=0.9, zorder=9)
        ax.plot(p['x'], marker_y, 'o', ms=marker_size, mfc=p['color'], mec='white', mew=0.65, zorder=12)
        boxes.append(Bbox.from_bounds(displayed[i, 0] - half, displayed[i, 1] - half, 2 * half, 2 * half))
        records.append({**p, 'marker_y': float(marker_y), 'vertical_offset_pt': float(shift_pt), 'marker_y_pt': float(displayed[i, 1] * 72 / fig.dpi), 'stack_group': int(root(i)), 'group_size': len(groups[root(i)]), 'true_peak_retained': True})
    ax._peak_marker_boxes = boxes
    return records

def salvar_tabela(frame, directory, stem, note, split_column=None):
    from openpyxl import Workbook
    from openpyxl.styles import Font, Alignment
    translated = frame.rename(columns=COLUNAS_PUBLICAS).copy()
    for column in translated.select_dtypes(include=['object']).columns:
        translated[column] = translated[column].map(lambda v: traduzir_texto(v) if isinstance(v, str) else v)
    translated.to_csv(directory / f'{stem}.csv', index=False, encoding='utf-8-sig')
    book = Workbook()
    book.remove(book.active)
    groups = list(translated.groupby(COLUNAS_PUBLICAS.get(split_column, split_column), sort=False)) if split_column else [('Resultados', translated)]
    for name, data in groups:
        sheet = book.create_sheet(str(name)[:31])
        sheet.append(list(data.columns))
        for row in data.itertuples(index=False, name=None):
            sheet.append([v.item() if isinstance(v, np.generic) else None if isinstance(v, float) and (not np.isfinite(v)) else v for v in row])
        sheet.freeze_panes = 'A2'
        sheet.auto_filter.ref = sheet.dimensions
        sheet.sheet_view.showGridLines = False
        for col in sheet.columns:
            sheet.column_dimensions[col[0].column_letter].width = min(35, max(17, len(str(col[0].value)) + 2))
            for cell in col:
                cell.font = Font(name='Times New Roman', size=11, bold=cell.row == 1)
                cell.alignment = Alignment(wrap_text=cell.row == 1, vertical='center')
                if cell.row > 1 and isinstance(cell.value, float):
                    cell.number_format = '0.000000E+00' if 'bruta' in str(col[0].value) else '0.000'
        sheet.row_dimensions[1].height = 42
    sheet = book.create_sheet('Definições')
    sheet.append(['Método e interpretação'])
    for line in note.splitlines():
        sheet.append([line])
    sheet.column_dimensions['A'].width = 110
    for row in sheet:
        row[0].alignment = Alignment(wrap_text=True)
        row[0].font = Font(name='Times New Roman', size=11)
    book.save(directory / f'{stem}.xlsx')
RAIZ = Path(__file__).resolve().parent.parent
DADOS_LOCAIS = RAIZ/'Conjunto de Dados'
compartilhados = RAIZ.parent/'Repositório Eixo Z'/'Conjunto de Dados'
padrao = DADOS_LOCAIS if (DADOS_LOCAIS/'SOM e Ciclos.xlsx').is_file() else compartilhados
DADOS = Path(os.environ.get('MARE_DADOS_DIR', str(padrao))).resolve()
EFEMERIDES = Path(os.environ.get('MARE_EFEMERIDES_DIR', str(DADOS))).resolve()
SAM = DADOS_LOCAIS/'SAM.txt' if (DADOS_LOCAIS/'SAM.txt').is_file() else DADOS/'SAM.txt'
EVENTOS = Path(os.environ.get('MARE_EVENTOS_DIR', str(DADOS_LOCAIS/'Eventos'))).resolve()
SERIES = RAIZ/'Séries de aceleração de maré'
NUMERICOS = RAIZ/'_processamento'/'numericos'
CACHE = RAIZ/'_processamento'/'cache'
MAPAS = RAIZ/'_processamento'/'mapas'
INTEGRACAO_SOM = SERIES/'Integração espacial SOM.npz'
MAPA_MENSAL = MAPAS/'mapas_mare_mensais_1874_2026.npz'

def caminho_serie(tag):
    return SERIES/f'Grandezas de maré {tag}.csv'

def criar_pastas():
    for path in [SERIES,NUMERICOS,CACHE,MAPAS]:
        path.mkdir(parents=True,exist_ok=True)

matplotlib.use('Agg')

def configurar_graficos():
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'STIXGeneral', 'DejaVu Serif'], 'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'mathtext.fontset': 'stix', 'font.weight': 'normal', 'axes.labelweight': 'normal', 'axes.titleweight': 'normal', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'figure.dpi': 120, 'savefig.facecolor': 'white', 'axes.unicode_minus': True, 'axes.spines.top': False, 'axes.spines.right': False})
configurar_graficos()

def peak_labels_register_peaks(ax, points):
    pending = getattr(ax, '_publication_peak_labels', [])
    pending.extend((dict(p) for p in points))
    ax._publication_peak_labels = pending

def peak_labels__intersects_segment(start, end, box):
    delta = np.asarray(end) - np.asarray(start)
    low, high = (0.0, 1.0)
    for j, lo, hi in [(0, box.x0, box.x1), (1, box.y0, box.y1)]:
        if abs(delta[j]) < 1e-12:
            if not lo <= start[j] <= hi:
                return False
        else:
            a, b = sorted(((lo - start[j]) / delta[j], (hi - start[j]) / delta[j]))
            low, high = (max(low, a), min(high, b))
            if high < low:
                return False
    return True

def peak_labels__curve_occupancy(ax, fig, gap):
    width, height = np.ceil(fig.bbox.size).astype(int)
    canvas = Image.new('1', (width, height))
    draw = ImageDraw.Draw(canvas)
    for line in ax.lines:
        if not line.get_visible() or len(line.get_xdata()) < 3:
            continue
        xy = line.get_transform().transform(line.get_path().vertices)
        finite = np.isfinite(xy).all(axis=1)
        boundaries = np.flatnonzero(np.diff(np.r_[False, finite, False]))
        stroke = int(np.ceil(line.get_linewidth() * fig.dpi / 72 + 2 * gap))
        for left, right in zip(boundaries[::2], boundaries[1::2]):
            if right - left >= 2:
                points = [tuple(v) for v in np.clip(xy[left:right], -1000000.0, 1000000.0)]
                draw.line(points, fill=1, width=max(1, stroke))
    return np.asarray(canvas, dtype=np.uint8)

def peak_labels__mask_hits(mask, box):
    left = max(0, int(np.floor(box.x0)))
    right = min(mask.shape[1], int(np.ceil(box.x1)) + 1)
    bottom = max(0, int(np.floor(box.y0)))
    top = min(mask.shape[0], int(np.ceil(box.y1)) + 1)
    return bool(mask[bottom:top, left:right].any())

def peak_labels__line_intersection(a, b, c, d):

    def cross(x, y):
        return x[0] * y[1] - x[1] * y[0]
    ab = np.asarray(b) - a
    cd = np.asarray(d) - c
    den = cross(ab, cd)
    if abs(den) < 1e-09:
        return False
    ac = np.asarray(c) - a
    t, u = (cross(ac, cd) / den, cross(ac, ab) / den)
    return 0.01 < t < 0.99 and 0.01 < u < 0.99

def peak_labels__choose_layout(ax, fig, renderer, points):
    dpi = fig.dpi
    padding = 2.0 * dpi / 72
    bounds = ax.get_window_extent(renderer).padded(-3 * dpi / 72)
    mask = peak_labels__curve_occupancy(ax, fig, 1.6 * dpi / 72)
    obstacles = list(getattr(ax, '_peak_marker_boxes', []))
    marker_box_ids = {id(box) for box in obstacles}
    for text in ax.texts:
        if text.get_visible() and text.get_text():
            box = text.get_window_extent(renderer).padded(padding)
            if box.overlaps(bounds):
                obstacles.append(box)
    if ax.get_legend() is not None:
        box = ax.get_legend().get_window_extent(renderer).padded(padding)
        if box.overlaps(bounds):
            obstacles.append(box)
    font = FontProperties(family='serif', size=8, weight='normal')
    merged = []
    for point in points:
        xy = ax.transData.transform((point['x'], point['y']))
        if not np.isfinite(xy).all() or not ax.get_window_extent(renderer).contains(*xy):
            continue
        twin = next((p for p in merged if p['text'] == point['text'] and np.linalg.norm(p['anchor'] - xy) < 3 * dpi / 72), None)
        if twin is not None:
            twin['merged_count'] += 1
            twin['color'] = '#343d46'
        else:
            merged.append({**point, 'anchor': xy, 'merged_count': 1})
    merged.sort(key=lambda p: (-p['anchor'][1], p['anchor'][0]))
    assert sum((p['merged_count'] for p in merged)) == len(points), 'Um rótulo de pico não foi desenhado'
    occupied = list(obstacles)
    leaders = []
    placed = []
    for point in merged:
        anchor = point['anchor']
        width, height, descent = renderer.get_text_width_height_descent(point['text'], font, ismath=False)
        height = max(height, 8 * dpi / 72)
        half = np.array([width / 2 + padding, height / 2 + padding])
        candidates = []
        for dy in [12, 22, 34, 48, 64, 84, 108, 140, -14, -28, -46, -70, -100, -140]:
            for dx in [0, -12, 12, -25, 25, -42, 42, -64, 64, -90, 90, -125, 125, -170, 170]:
                candidates.append(anchor + np.array([dx, dy]) * dpi / 72)
        for y in np.linspace(bounds.y0 + half[1], bounds.y1 - half[1], 16):
            for x in np.linspace(bounds.x0 + half[0], bounds.x1 - half[0], 32):
                candidates.append(np.array([x, y]))
        choices = []
        for center in candidates:
            box = Bbox.from_extents(*center - half, *center + half)
            if not (bounds.contains(box.x0, box.y0) and bounds.contains(box.x1, box.y1)):
                continue
            if any((box.overlaps(other) for other in occupied)) or peak_labels__mask_hits(mask, box):
                continue
            if any((peak_labels__intersects_segment(a, b, box) for a, b in leaders)):
                continue
            edge = np.clip(anchor, center - half, center + half)
            if any((peak_labels__intersects_segment(anchor, edge, other) for other in occupied if id(other) not in marker_box_ids and (not other.contains(*anchor)))):
                continue
            distance = np.linalg.norm(center - anchor) / (dpi / 72)
            crosses = sum((peak_labels__line_intersection(anchor, edge, a, b) for a, b in leaders))
            score = distance + 0.12 * abs(center[0] - anchor[0]) / (dpi / 72)
            score += 8 if center[1] < anchor[1] else 0
            score += 80 * crosses
            choices.append((score, center, box, edge))
        if not choices:
            raise RuntimeError(f"Não foi possível posicionar o rótulo sem sobreposição: {point['text']}")
        _, center, box, edge = min(choices, key=lambda c: c[0])
        occupied.append(box)
        leaders.append((anchor, edge))
        placed.append({**point, 'center': center, 'box': box})
    return (placed, mask, obstacles)

def peak_labels_place_peak_labels(fig):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    reports = []
    for ax in fig.axes:
        points = getattr(ax, '_publication_peak_labels', None)
        if not points:
            continue
        for old in getattr(ax, '_placed_publication_peak_labels', []):
            old.remove()
        placed, mask, obstacles = peak_labels__choose_layout(ax, fig, renderer, points)
        artists = []
        for point in placed:
            fraction = ax.transAxes.inverted().transform(point['center'])
            annotation = ax.annotate(point['text'], xy=(point['x'], point['y']), xycoords='data', xytext=fraction, textcoords='axes fraction', ha='center', va='center', fontsize=8, color=point['color'], fontfamily='serif', fontweight='normal', arrowprops={'arrowstyle': '-', 'color': point['color'], 'lw': 0.55, 'shrinkA': 2, 'shrinkB': 3, 'connectionstyle': 'arc3,rad=0'}, annotation_clip=False, zorder=8)
            annotation.set_in_layout(False)
            artists.append(annotation)
        ax._placed_publication_peak_labels = artists
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        boxes = []
        from matplotlib.text import Text
        for annotation in artists:
            box = Text.get_window_extent(annotation, renderer).padded(0.7 * fig.dpi / 72)
            assert not peak_labels__mask_hits(mask, box), f'Rótulo sobre uma curva: {annotation.get_text()}'
            assert not any((box.overlaps(b) for b in boxes + obstacles)), f'Rótulos sobrepostos: {annotation.get_text()}'
            boxes.append(box)
        reports.append({'labels_requested': len(points), 'labels_drawn': len(artists), 'labels_on_curves': 0, 'overlapping_labels': 0, 'labels': [{'text': p['text'], 'period': float(p['x']), 'peak_value': float(p['y']), 'merged_count': p['merged_count'], 'label_axes_fraction': ax.transAxes.inverted().transform(p['center']).tolist()} for p in placed]})
    return reports
COLUNAS_PUBLICAS = {'series': 'serie', 'group': 'grupo', 'variable': 'grandeza', 'rank': 'ordem', 'period_yr': 'periodo_anos', 'frequency_per_yr': 'frequencia_ano_inverso', 'power_raw': 'potencia_espectral_bruta', 'amplitude_rms_raw': 'amplitude_espectral_RMS_bruta', 'power_normalized': 'potencia_normalizada', 'amplitude_normalized': 'amplitude_normalizada', 'power_fraction_percent': 'fracao_potencia_total_pct', 'input_unit': 'unidade_entrada', 'sample_count': 'numero_amostras', 'cadence_yr': 'cadencia_anos', 'band': 'banda', 'period_min_yr': 'periodo_minimo_anos', 'period_max_yr': 'periodo_maximo_anos', 'coherence_mean_band': 'coerencia_media_banda', 'p_mean_band': 'p_media_banda', 'significant_area_percent': 'area_significativa_pct', 'valid_cells': 'celulas_validas', 'significant_cells': 'celulas_significativas', 'coherence_mean_significant': 'coerencia_media_area_significativa', 'surrogates': 'numero_substitutas', 'phase_mean_deg_band': 'fase_media_circular_banda_graus', 'phase_resultant_band': 'resultante_circular_banda', 'lag_mean_yr_band': 'defasagem_media_banda_anos', 'lag_equivalent_yr_band': 'defasagem_equivalente_banda_anos', 'phase_mean_deg_significant': 'fase_media_circular_area_significativa_graus', 'phase_resultant_significant': 'resultante_circular_area_significativa', 'lag_mean_yr_significant': 'defasagem_media_area_significativa_anos', 'lag_equivalent_yr_significant': 'defasagem_equivalente_area_significativa_anos'}
TRADUCOES = {'Normalized RMS amplitude': 'Amplitude espectral RMS normalizada', 'Normalized amplitude': 'Amplitude normalizada', 'Normalized power': 'Potência normalizada', 'Period (yr)': 'Período (anos)', 'Astronomical year': 'Ano astronômico', 'Wavelet coherence': 'Coerência wavelet', 'Local significance:': 'Significância local:', 'COI boundary': 'Limite do cone de influência', 'signed quantities': 'grandezas assinadas', 'absolute values': 'módulos', 'Annual/subannual': 'Anual/subanual', 'Monthly Sunspot Number (SSN)': 'Número mensal de manchas solares (NMS)', 'Sunspot Number (SSN)': 'Número de manchas solares (NMS)', 'Sunspot number': 'Número de manchas solares', 'Total SSN': 'NMS total', 'Monthly mean': 'Média mensal', 'Monthly SSN': 'NMS médio mensal', 'Smoothed SSN': 'NMS alisado', '13-month smoothed': 'Alisamento de 13 meses', 'Monthly': 'Mensal', 'Annual': 'Anual', 'Decadal': 'Decadal', 'North': 'Norte', 'South': 'Sul', 'Year': 'Ano', 'Mercury': 'Mercúrio', 'Venus': 'Vênus', 'Earth': 'Terra', 'Mars': 'Marte', 'Jupiter': 'Júpiter', 'Saturn': 'Saturno', 'Uranus': 'Urano', 'Neptune': 'Netuno', 'Jan ': 'jan. ', 'Jul ': 'jul. ', 'BCE': 'AEC', ' CE': ' EC', 'SSN': 'NMS', 'GSN': 'NGM', 'signed': 'assinadas', 'absolute': 'modulos', 'solar': 'solar', 'power': 'potencia', 'amplitude': 'amplitude', 'Definitions': 'Definições', 'Results': 'Resultados', 'Method and interpretation': 'Método e interpretação'}

def traduzir_texto(texto):
    value = str(texto)
    for a, b in sorted(TRADUCOES.items(), key=lambda item: -len(item[0])):
        if a in ('signed', 'absolute', 'solar', 'power', 'amplitude'):
            if value == a:
                value = b
        else:
            value = value.replace(a, b)
    value = re.sub('\\bSC\\s*(\\d+)', 'CS \\1', value)
    if re.fullmatch('[−-]?\\d+\\.\\d+', value):
        value = value.replace('.', ',')
    value = value.replace('\\leq0.05', '\\leq0{,}05')
    return value

def traduzir_figura(figura):
    figura.canvas.draw()
    for ax in figura.axes:
        for axis in (ax.xaxis, ax.yaxis):
            formatter = axis.get_major_formatter()
            if not getattr(formatter, '_traducao_mare', False):
                novo = FuncFormatter(lambda valor, pos, f=formatter: traduzir_texto(f(valor, pos)))
                novo._traducao_mare = True
                axis.set_major_formatter(novo)
    for item in figura.findobj(match=Text):
        if item.get_text():
            item.set_text(traduzir_texto(item.get_text()))
    figura.canvas.draw()
