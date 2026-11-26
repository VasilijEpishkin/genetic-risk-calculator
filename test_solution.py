from decimal import Decimal as D
from pathlib import Path

import pytest
from openpyxl import load_workbook
from solution import GeneticRiskCalculator, normalize_genotype, roundup, score_contributions, classify, MISSING, write_results

SOURCE = Path(__file__).with_name('original.xlsx')

@pytest.mark.parametrize('value,expected', [('0.121','0.13'),('-0.121','-0.13'),('0.12','0.12'),('-0.12','-0.12'),('0.07','0.07'),('-0.07','-0.07'),('0','0.00')])
def test_roundup(value, expected):
    assert roundup(value) == D(expected)

@pytest.mark.parametrize('value,expected', [('T/C','C/T'),(' c / t ','C/T'),('T','T'),('ПРОВЕРИТЬ',''),('', ''), (None,''), ('A/B',''), ('C/T/G','')])
def test_normalize(value, expected):
    assert normalize_genotype(value) == expected

@pytest.mark.parametrize('values,minimum,expected', [(['-1','0','0'],3,D('-.34')),(['0','0.5'],2,D('.25')),(['2'],1,D('1')),(['-2'],1,D('-1')),(['0'],2,None),([],0,None)])
def test_score(values, minimum, expected):
    assert score_contributions(list(map(D, values)), minimum) == expected

@pytest.mark.parametrize('score,level', [('-1','high'),('-.76','high'),('-.75','medium'),('-.15','low'),('.15','protective'),('1','protective')])
def test_threshold(score, level):
    thresholds = [(D(x), name, name+' text') for x,name in [('-1','high'),('-.75','medium'),('-.15','low'),('.15','protective')]]
    assert classify(D(score), thresholds) == (level,level+' text')


def test_original_workbook():
    calc = GeneticRiskCalculator(SOURCE)
    actual = {(r['sample'],r['trait']):(r['score'],r['level'],r['valid_inputs']) for r in calc.process_all()}
    traits = ['OXIDATIVE_STRESS','LIPID_TG','VITAMIN_D']
    expected = [
        [(D('-0.38'),'medium',4),(D('-0.09'),'low',3),(D('-0.34'),'medium',3)],
        [(D('-0.84'),'high',3),(D('0.00'),'low',3),(D('-0.75'),'medium',3)],
        [(D('-0.34'),'medium',3),(D('-0.67'),'medium',3),(D('0.00'),'low',2)],
        [(D('-0.50'),'medium',4),(D('0.00'),'low',3),(MISSING,'N/A',1)],
        [(D('0.00'),'low',4),(D('0.17'),'protective',3),(D('0.00'),'low',3)],
    ]
    assert actual == {(f'S{i:02}',t):v for i, row in enumerate(expected,1) for t,v in zip(traits,row)}
    assert len(calc.samples) == 5
    assert calc.weights['LIPID_TG','rs662799','A/G'] == D('-.5')
    assert any('heterozygous male X' in x for x in calc.issues)
    assert any('S02 rs1050450' in x for x in calc.issues)
    assert any('Conflicting weights' in x for x in calc.issues)


def test_xlsx_output(tmp_path):
    path = tmp_path / 'results.xlsx'
    write_results(GeneticRiskCalculator(SOURCE).process_all(), path)
    workbook = load_workbook(path, data_only=True)
    sheet = workbook['Результаты']
    rows = list(sheet.values)
    assert rows[0] == ('sample', 'trait', 'score', 'level', 'conclusion', 'valid_inputs', 'min_inputs')
    assert len(rows) == 16
    assert rows[1][2] == -0.38
    assert rows[1][4] == 'Умеренно повышенный генетический риск нарушений антиоксидантной защиты.'
    assert sheet['C2'].number_format == '0.00'
    missing = next(row for row in rows[1:] if row[:2] == ('S04', 'VITAMIN_D'))
    assert missing[2:5] == (MISSING, 'N/A', MISSING)
    workbook.close()


def test_rounding_before_level():
    score = score_contributions([D('0.141')], 1)
    assert score == D('0.15')
    thresholds = [(D('-0.15'), 'low', 'low text'), (D('0.15'), 'protective', 'protective text')]
    assert classify(score, thresholds)[0] == 'protective'


def test_male_x_single_allele_accepted():
    calc = GeneticRiskCalculator(SOURCE)
    s02 = next(s for s in calc.samples if s['Образец'] == 'S02')
    assert calc.contribution(s02, 'OXIDATIVE_STRESS', 'rs1050828') == D('-1')


def test_female_x_single_allele_rejected():
    calc = GeneticRiskCalculator(SOURCE)
    sample = dict(next(s for s in calc.samples if s['Образец'] == 'S02'), Пол='female')
    assert calc.contribution(sample, 'OXIDATIVE_STRESS', 'rs1050828') is None
    assert any('haploid' in x for x in calc.issues)


def modified_copy(tmp_path, sheet, mutate):
    workbook = load_workbook(SOURCE)
    mutate(workbook[sheet])
    path = tmp_path / 'modified.xlsx'
    workbook.save(path)
    return path


def test_invalid_weight_value(tmp_path):
    def mutate(ws):
        ws['E2'] = 'abc'
    with pytest.raises(ValueError, match='Invalid reference weight'):
        GeneticRiskCalculator(modified_copy(tmp_path, 'Вклады', mutate))


def test_gene_name_conflict(tmp_path):
    def mutate(ws):
        ws['B2'] = 'WRONG'
    with pytest.raises(ValueError, match='Gene mismatch'):
        GeneticRiskCalculator(modified_copy(tmp_path, 'Вклады', mutate))


def test_duplicate_rsid(tmp_path):
    def mutate(ws):
        ws.append(['SOD2', 'rs4880', '6', 'C/T'])
    with pytest.raises(ValueError, match='Duplicate rsID'):
        GeneticRiskCalculator(modified_copy(tmp_path, 'Варианты', mutate))
