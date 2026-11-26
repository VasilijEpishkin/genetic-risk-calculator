import argparse
import logging
from decimal import Decimal, InvalidOperation, ROUND_UP
from pathlib import Path

import pandas as pd
from openpyxl import Workbook

LOG = logging.getLogger(__name__)
MISSING = 'Недостаточно данных'


def normalize_genotype(value):
    if not isinstance(value, str):
        return ''
    alleles = [a.strip().upper() for a in value.split('/')]
    if len(alleles) not in (1, 2) or any(a not in {'A', 'C', 'G', 'T'} for a in alleles):
        return ''
    return '/'.join(sorted(alleles))


def roundup(value, decimals=2):
    return Decimal(str(value)).quantize(Decimal(1).scaleb(-decimals), rounding=ROUND_UP)


def score_contributions(values, minimum):
    if not values or len(values) < minimum:
        return None
    avg = sum(values, Decimal(0)) / len(values)
    return roundup(max(Decimal(-1), min(Decimal(1), avg)))


def classify(score, thresholds):
    eligible = [row for row in thresholds if row[0] <= score]
    if not eligible:
        raise ValueError(f'No matching threshold for {score}')
    _, level, conclusion = max(eligible, key=lambda row: row[0])
    return level, conclusion


def read_rows(book, sheet, columns, key):
    df = pd.read_excel(book, sheet_name=sheet, usecols=columns, dtype=str, keep_default_na=False)
    return df.loc[df[key].str.strip().ne(''), columns].to_dict('records')


class GeneticRiskCalculator:
    def __init__(self, excel_path):
        self.issues = []
        with pd.ExcelFile(excel_path) as book:
            variants = read_rows(book, 'Варианты', ['Ген', 'rsID', 'Хромосома', 'Аллели'], 'rsID')
            rsids = [r['rsID'].strip() for r in variants]
            if len(set(rsids)) != len(rsids):
                raise ValueError('Duplicate rsID in variants sheet')
            self.variants = {r['rsID']: r for r in variants}
            self.traits = read_rows(book, 'Признаки', ['Код признака', 'Варианты', 'Минимум входов'], 'Код признака')
            weights = read_rows(book, 'Вклады', ['Код признака', 'Ген', 'rsID', 'Генотип', 'Вклад'], 'Код признака')
            thresholds = read_rows(book, 'Пороги', ['Код признака', 'Нижняя граница', 'Уровень', 'Заключение'], 'Код признака')
            self.columns = {rs: f"{r['Ген']} {rs}" for rs, r in self.variants.items()}
            self.samples = read_rows(book, 'Образцы', ['Образец', 'Пол', *self.columns.values()], 'Образец')
        self.weights = {}
        for row in weights:
            key = (row['Код признака'], row['rsID'], normalize_genotype(row['Генотип']))
            try:
                value = Decimal(row['Вклад'])
            except InvalidOperation:
                raise ValueError(f'Invalid reference weight: {key}') from None
            if not key[2] or not value.is_finite():
                raise ValueError(f'Invalid reference weight: {key}')
            if row['rsID'] not in self.variants or row['Ген'].strip() != self.variants[row['rsID']]['Ген'].strip():
                raise ValueError(f"Gene mismatch for {row['rsID']}: {row['Ген']!r} in weights")
            if key in self.weights and self.weights[key] != value:
                self.warn(f'Conflicting weights {key}: {self.weights[key]} vs {value}; first retained')
            self.weights.setdefault(key, value)
        self.thresholds = {}
        for r in thresholds:
            self.thresholds.setdefault(r['Код признака'], []).append((Decimal(r['Нижняя граница']), r['Уровень'], r['Заключение']))
        for trait in self.traits:
            code = trait['Код признака']
            rsids = [v.strip() for v in trait['Варианты'].split(',')]
            if len(set(rsids)) != len(rsids) or not set(rsids) <= self.variants.keys():
                raise ValueError(f'Invalid trait variants: {code}')
            if not 1 <= int(trait['Минимум входов']) <= len(rsids):
                raise ValueError(f'Invalid minimum: {code}')
            bounds = [r[0] for r in self.thresholds.get(code, [])]
            if not bounds or min(bounds) > -1 or len(bounds) != len(set(bounds)):
                raise ValueError(f'Invalid thresholds: {code}')

    def warn(self, message):
        self.issues.append(message)
        LOG.warning(message)

    def contribution(self, sample, code, rs):
        raw = sample[self.columns[rs]]
        genotype = normalize_genotype(raw)
        variant = self.variants[rs]
        alleles = genotype.split('/') if genotype else []
        allowed = set(variant['Аллели'].split('/'))
        male_x = variant['Хромосома'].upper() == 'X' and sample['Пол'].strip().lower() == 'male'
        if male_x and len(set(alleles)) > 1:
            self.warn(f"{sample['Образец']} {rs}: heterozygous male X call {raw}; excluded")
            return None
        key = (code, rs, genotype)
        if not alleles or not set(alleles) <= allowed or key not in self.weights:
            self.warn(f"{sample['Образец']} {rs}: invalid/missing/unmapped genotype {raw!r}; excluded")
            return None
        if len(alleles) == 1 and not male_x:
            self.warn(f"{sample['Образец']} {rs}: unexpected haploid call {raw!r}; excluded")
            return None
        return self.weights[key]

    def process_all(self):
        results = []
        for sample in self.samples:
            for trait in self.traits:
                code = trait['Код признака']
                rsids = [v.strip() for v in trait['Варианты'].split(',')]
                values = []
                for rs in rsids:
                    value = self.contribution(sample, code, rs)
                    if value is not None:
                        values.append(value)
                minimum = int(trait['Минимум входов'])
                score = score_contributions(values, minimum)
                if score is None:
                    level, conclusion = 'N/A', MISSING
                else:
                    level, conclusion = classify(score, self.thresholds[code])
                results.append(dict(sample=sample['Образец'], trait=code, score=MISSING if score is None else score, level=level, conclusion=conclusion, valid_inputs=len(values), min_inputs=minimum))
        return results


def write_results(results, path):
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = 'Результаты'
    columns = ['sample', 'trait', 'score', 'level', 'conclusion', 'valid_inputs', 'min_inputs']
    sheet.append(columns)
    for result in results:
        sheet.append([result[column] for column in columns])
        sheet.cell(sheet.max_row, 3).number_format = '0.00'
    sheet.freeze_panes = 'A2'
    sheet.auto_filter.ref = sheet.dimensions
    for column, width in zip('ABCDEFG', [12, 24, 25, 15, 85, 16, 15]):
        sheet.column_dimensions[column].width = width
    workbook.save(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('input', type=Path)
    parser.add_argument('-o', '--output', type=Path, default=Path('results.xlsx'))
    args = parser.parse_args()
    logging.basicConfig(level=logging.WARNING, format='%(levelname)s: %(message)s')
    calc = GeneticRiskCalculator(args.input)
    results = calc.process_all()
    write_results(results, args.output)
    print(f'{len(results)} results written to {args.output}')


if __name__ == '__main__':
    main()
