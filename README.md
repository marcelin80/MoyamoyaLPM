# MoyamoyaLPM

Bozkurt & Bozkurt (2023) 0D 집중 순환 모델의 재현과 검증 기록입니다. 성인, 소아, 대동맥 축착 조건을 포함합니다.

## 실행

```bash
pip install -r requirements.txt
PYTHONPATH=src python3 scripts/run_reproduction.py
PYTHONPATH=src python3 scripts/run_child_coarctation.py
PYTHONPATH=src python3 scripts/run_cvr_collaterals.py
PYTHONPATH=src python3 scripts/run_regional_cvr.py
PYTHONPATH=src python3 scripts/compare_clinical_flows.py
PYTHONPATH=src python3 -m pytest tests/test_reproduction.py tests/test_regional.py tests/test_clinical_compare.py
```

성인 기저 결과는 `results/reproduction.json`과 `results/baseline_vs_table1.csv`에 있습니다. 소아와 축착 결과는 `results/child_coarctation.json`과 `results/child_coarctation_vs_table1.csv`에 있습니다. 공유 연막 회로의 측부와 CVR 결과는 `results/cvr_collaterals.json`과 `results/cvr_collaterals.csv`에 있습니다. 영역 구획 회로의 결과는 `results/regional_cvr.json`, `results/regional_cvr.csv`, `results/regional_stage_cbf.json`에 있습니다. 이미 실행한 혈관 유량과 CVR을 공개 임상 집계와 대조한 결과는 `results/clinical_flow_comparison.json`과 `results/clinical_flow_comparison.csv`에 있습니다. 이 대조는 저항, 확장 계수, 측부 저항을 바꾸지 않습니다.

## 모델

- 파라미터: 2023년 보충표 S1–S4. 축착은 표 S2의 괄호 값입니다.
- 회로: 2023년 그림 1. 안구동맥은 안구 결절에서 연막 결절로 연결되고, 표 S3·S4의 `R`은 그림의 Rl/Rr로 안구 결절과 두개내 ICA 결절 사이에 둡니다.
- 총 혈액량은 논문에 없어, 성인 2200 mL와 소아 1000 mL를 각 건강군의 대동맥압과 심박출량에만 맞춰 고정했습니다. 축착에도 같은 연령군 값을 씁니다. 뇌혈류나 CVR 목표에는 맞추지 않았습니다.
- 적분: BDF, 30초, 마지막 심장 주기 평균

- 영역 확장: 좌우 ACA, MCA, PCA, SCA 결절이 공유 연막 결절로 모입니다. 공유 결절은 공개된 연막 저항과 컴플라이언스를 유지합니다. 공유 연막 재현 경로는 바꾸지 않았습니다.

감사 결론은 `docs/audit_report.md`에 있습니다. 소아 단계 4 총 CBF는 표 S4를 그대로 쓰면 Table 1보다 높습니다. 영역 회로의 병기 기저 CBF는 공유 회로 재현과 1% 이내로 같습니다.
