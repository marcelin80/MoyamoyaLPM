# MoyamoyaLPM

Bozkurt & Bozkurt (2023) 성인 0D 집중 순환 모델의 재현과 검증 기록입니다.

## 실행

```bash
pip install -r requirements.txt
PYTHONPATH=src python3 scripts/run_reproduction.py
PYTHONPATH=src python3 -m pytest tests/test_reproduction.py
```

결과는 `results/reproduction.json`과 `results/baseline_vs_table1.csv`에 저장됩니다.

## 모델

- 파라미터: 2023년 보충표 S1–S3
- 회로: 2023년 그림 1. 안구동맥은 안구 결절에서 연막 결절로 연결되고, 표 S3의 `R = 0.018`은 그림의 Rl/Rr로 안구 결절과 두개내 ICA 결절 사이에 둡니다.
- 총 혈액량 2200 mL는 논문에 없어, 건강군 대동맥압과 심박출량에만 맞춰 고정했습니다. 뇌혈류나 CVR 목표에는 맞추지 않았습니다.
- 적분: BDF, 30초, 마지막 심장 주기 평균

감사 결론은 `docs/audit_report.md`에 있습니다.
