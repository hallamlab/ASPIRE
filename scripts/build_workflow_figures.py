#!/usr/bin/env python3
"""Build the detailed workflow and reproduce the approved brief artwork exactly.

Requires CairoSVG and locally installed Trebuchet MS for the detailed PDF.
The SVG source preserves the Illustrator-exported brief lettering as outlines.
"""
from pathlib import Path
import shutil
import subprocess
from xml.etree import ElementTree as ET
import cairosvg

ROOT = Path(__file__).resolve().parents[1]
NS = 'http://www.w3.org/2000/svg'
ET.register_namespace('', NS)

# The page carries process IDs, thresholds and test definitions.
SHARED = [
    ('Prepare reads', 'Cutadapt (optional) · fastp · VSEARCH · SeqKit'),
    ('Infer and count ASVs', 'Dereplication · UNOISE · UCHIME · read mapping'),
    ('Align and assign taxonomy', 'SINA · QIIME 2 · SILVA'),
    ('Remove control-associated ASVs (optional)', 'Biological depth QC · union of TECH and BIO calls'),
    ('Screen non-target sequences', 'MITOMASTER · BLAST+ reference matches'),
    ('Filter ASVs', 'Abundance · prevalence · taxonomy'),
    ('Prepare analysis tables', 'Join metadata · select raw or corrected counts'),
]
ASV = [
    ('Diversity and richness', 'Full-cohort diversity · study-cohort collectors'),
    ('Clustering and outliers', 'CLR profiles · UMAP · HDBSCAN'),
    ('Indicator species', 'Group and multigroup permutation tests'),
    ('Taxa and study contrasts', 'Clustermaps · paired tests · power'),
    ('Microbial networks', 'SPIEC-EASI · Leiden modules · null topology'),
]
VOC = [
    ('Sample-level associations', 'Match libraries and VOCs · Spearman tests'),
    ('Patient-level associations', 'Relative abundance vs. CLR · permutations'),
    ('Association heatmaps', 'VOC–ASV and VOC profiles · indicator overlays'),
    ('Case–control comparisons', 'Mann–Whitney permutations · BH adjustment'),
]


def element(parent, tag, text=None, **attrs):
    child = ET.SubElement(parent, f'{{{NS}}}{tag}',
                          {k.replace('_', '-'): str(v) for k, v in attrs.items()})
    child.text = text
    return child


def build_detailed():
    width, height = 1080, 1400
    svg = ET.Element(f'{{{NS}}}svg', width=str(width), height=str(height),
                     viewBox=f'0 0 {width} {height}', role='img',
                     **{'aria-labelledby': 'title desc', 'data-workflow-style': 'aspire-approved-branched'})
    element(svg, 'title', 'ASPIRE detailed workflow', id='title')
    element(svg, 'desc', 'Shared read processing, taxonomy, contamination removal, filtering and metadata preparation split into ASV and optional ASV–VOC analyses. Genome linkage consumes filtered sequences independently of network inference. Results converge on summary reporting. Analysis spines group operations rather than impose a serial execution schedule.', id='desc')
    element(svg, 'rect', x=0, y=0, width=width, height=height, fill='#FFFFFF')
    element(svg, 'style', 'text{font-family:"Trebuchet MS",sans-serif;fill:#111111}.wire{fill:none;stroke:#111111;stroke-width:1.5;marker-end:url(#arrow)}.stage{font-weight:bold}')
    defs = element(svg, 'defs')
    marker = element(defs, 'marker', id='arrow', viewBox='0 0 10 10', refX=10, refY=5,
                     markerWidth=7, markerHeight=7, orient='auto')
    element(marker, 'path', d='M0 0 L10 5 L0 10z', fill='#111111')

    def text(x, y, value, size=18, anchor='middle', bold=False):
        parent = element(svg, 'text', x=x, y=y, font_size=size, text_anchor=anchor)
        if bold:
            parent.set('class', 'stage')
        for i, line in enumerate(value.split('\n')):
            element(parent, 'tspan', line, x=x, dy=0 if i == 0 else size*1.2)

    def node(x, y, kind):
        if kind == 'compute':
            element(svg, 'path', d=f'M{x} {y-10} L{x+10} {y} L{x} {y+10} L{x-10} {y}Z',
                    fill='#FFFFFF', stroke='#010101', stroke_width=1)
        else:
            fill, stroke = {'input': ('#DAE8F6', '#6D8EBF'),
                           'output': ('#D5E7D4', '#81B366')}[kind]
            element(svg, 'circle', cx=x, cy=y, r=9, fill=fill, stroke=stroke, stroke_width=3)

    def wire(path, arrow=True, dashed=False):
        attrs = {'class': 'wire'} if arrow else dict(fill='none', stroke='#111111', stroke_width=1.5)
        if dashed:
            attrs['stroke-dasharray'] = '5 5'
        element(svg, 'path', d=path, **attrs)

    def stage_label(x, y, stage):
        title, method = stage
        text(x, y - 6, title, 19, bold=True)
        text(x, y + 19, method, 16)

    for x, name in [(370, 'Paired FASTQs'), (650, 'Manifest and sample metadata')]:
        text(x, 31, name)
        node(x, 58, 'input')
    wire('M380 58 H640', arrow=False)
    wire('M510 58 V119')
    for y, kind, name in [(136, 'input', 'Input'), (175, 'compute', 'Process'),
                          (214, 'output', 'Output')]:
        node(788, y, kind)
        text(812, y + 6, name, 17, 'start')

    for i, stage in enumerate(SHARED):
        y = 130 + 72 * i
        node(510, y, 'compute')
        stage_label(290, y, stage)
        wire(f'M510 {y + 10} V{y + 62 if i < len(SHARED) - 1 else 640}')

    # Genome linkage depends on the filtered FASTA, before metadata preparation.
    wire('M520 490 H778')
    text(646, 475, 'Filtered FASTA', 16)
    node(788, 386, 'input')
    text(908, 382, 'Genome references')
    text(908, 405, '(optional)', 16)
    wire('M788 396 V479')
    node(788, 490, 'compute')
    stage_label(928, 490, ('ASV–genome linkage', 'Identity · coverage · taxonomy'))
    wire('M788 500 V552')
    node(788, 562, 'output')
    text(924, 558, 'Genome-linkage tables')
    text(924, 582, 'Network overlays · module anchors', 16)

    node(510, 650, 'output')
    text(290, 656, 'Metadata-linked ASV counts', 20, bold=True)
    wire('M510 660 V710 H424 V1230', arrow=False)
    wire('M510 710 H656 V1230', arrow=False)
    node(903, 674, 'input')
    text(903, 649, 'Processed VOCs (optional)')
    wire('M893 674 H656 V708')

    text(198, 769, 'ASV analysis', 25, bold=True)
    text(877, 769, 'ASV–VOC analysis', 25, bold=True)
    for stages, rail, x, label_x in [(ASV, 424, 385, 198), (VOC, 656, 695, 877)]:
        for i, stage in enumerate(stages):
            y = 820 + 89 * i
            node(x, y, 'compute')
            stage_label(label_x, y, stage)
            edge = x + 10 if x < rail else x - 10
            wire(f'M{rail} {y} H{edge}')
        node(rail, 1240, 'output')
    text(320, 1246, 'ASV results')
    text(765, 1246, 'VOC results')

    # The two small breaks mark crossings of the branch spines, not junctions.
    wire('M385 1008 V1032 H418', arrow=False, dashed=True)
    wire('M430 1032 H650', arrow=False, dashed=True)
    wire('M662 1032 H695 V1009', dashed=True)
    text(540, 1057, 'Indicator membership', 16)

    wire('M424 1250 V1295 H656 V1250', arrow=False)
    wire('M540 1295 V1331')
    node(540, 1341, 'output')
    text(540, 1380, 'Tables, figures and run report', 22, bold=True)
    target=ROOT/'docs/assets/workflow.svg'
    ET.ElementTree(svg).write(target,encoding='unicode')
    family=subprocess.check_output(['fc-match','--format=%{family}','Trebuchet MS'],text=True)
    if 'Trebuchet MS' not in family:
        raise RuntimeError('Install Trebuchet MS before exporting the detailed PDF.')
    cairosvg.svg2pdf(url=str(target),write_to=str(target.with_suffix('.pdf')))
    # Use the same complete canvas, without introducing extra display margins.
    shutil.copyfile(target,ROOT/'docs/assets/diagrams/workflow.svg')
    print('Built detailed branched workflow SVG, PDF and preview')


def build_brief():
    source=ROOT/'docs/diagrams/workflow-brief.source.svg'
    target=ROOT/'docs/assets/workflow-brief.svg'
    shutil.copyfile(source,target)
    cairosvg.svg2pdf(url=str(source),write_to=str(target.with_suffix('.pdf')))
    shutil.copyfile(source,ROOT/'docs/assets/diagrams/workflow-brief.svg')
    print('Reproduced approved brief SVG, PDF and preview')


if __name__=='__main__':
    build_brief()
    build_detailed()
