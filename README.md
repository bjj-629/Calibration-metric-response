# 이진 예측모형에서 예측확률 변화에 따른 보정지표의 반응 비교

**Comparison of Calibration Metric Responses to Changes in Predicted Probabilities for Binary Prediction Models**

이 저장소에는 논문의 분석 코드, 결과 자료, 그리고 본문에 싣지 않은 보충자료가 있습니다.

## 보충자료

[`supplementary/Supplementary_Material.docx`](supplementary/Supplementary_Material.docx) (같은 내용: [`Supplementary_Material.md`](supplementary/Supplementary_Material.md))

| 항목 | 내용 |
|---|---|
| [표 S1] | 민감도 분석에서 주 분석과 반응계수의 부호가 같은 비교의 수 |
| [표 S2] | 변형 강도(f = 0.75, 0.50, 0.25; λ = 0.75, 0.25)별 평균 이동거리와 반응계수 |
| [표 S3] | ECE 구간 수(B = 5, 10, 15)와 ICI 평활화 비율(0.50, 0.75, 1.00)별 반응계수 |
| [표 S4] | 검증표본 크기(n = 100, 300, 500)별 반응계수 |
| [표 S5] | 95% 몬테카를로 구간이 0을 포함한 지표 쌍의 반응계수 차이 |
| [표 S6] | 실제자료 2,000회 반복 분할에서 지표 변화의 방향별 비율 |
| [그림 S1], [그림 S2] | 대표 불일치 조건(Mid, π = 0.05, 전역하향)의 지표 변화 분해 |

## 폴더 구성

```
code/
  simulation/01_simulation.R              모의실험(주 분석 + 민감도 분석)
  real_data/02_real_data_2000_splits.R    Bank Marketing 2,000회 반복 분할
  figures/main_figures.R                  본문 [그림 1]~[그림 3]
  figures/supplementary_decomposition.R   보충자료 [그림 S1], [그림 S2]
results/
  simulation/
    table2_validation_auc.csv             설계조건별 검증 AUC (본문 [표 2])
    main_response_summary.csv             주 분석 반응계수 (n = 100, 300, 500)
    response_summary.csv                  변형 강도별 반응계수
    metric_settings_summary.csv           ECE 구간 수·ICI 평활화 비율별 반응계수
    paired_difference.csv                 같은 반복에서 계산한 지표 쌍의 반응계수 차이
    sessionInfo.txt
  real_data/
    bank_marketing_2000_repetitions.csv   반복 분할별 지표값과 변화량
supplementary/
  Supplementary_Material.docx
  Supplementary_Material.md
  figures/
```

## 실행 방법

R 4.4.0에서 작성하고 실행했습니다. 실행 순서는 다음과 같습니다.

1. **모의실험:** `code/simulation/01_simulation.R`
   - 결과 폴더는 `ROOT_DIR`, 사용할 코어 수는 `WORKERS`로 지정합니다.
   - `MAX_ITER <- 10L`로 시험 실행한 뒤 `MAX_ITER <- B`로 본 실행합니다.
   - 기본 설정(`N_TEST_VALUES <- c(100L, 300L, 500L)`)으로 실행하면 결과가 `ROOT_DIR/simulation_n100-300-500_fixed` 폴더에 저장됩니다.
   - 시드: 훈련자료는 `500000000 + design_id*10000 + 2*iter - 1`, 검증자료는 `… + 2*iter`입니다. 난수생성기는 Mersenne-Twister / Inversion / Rejection으로 지정합니다.
2. **실제자료:** `code/real_data/02_real_data_2000_splits.R`
   - 실행 전 [UCI Bank Marketing](https://doi.org/10.24432/C5K306)에서 전체 자료 파일 `bank-full.csv`(45,211건)를 내려받아 `bank_data/` 폴더에 둡니다.
   - 사용 패키지: `pROC`, `future`, `future.apply`
3. **그림:** `code/figures/main_figures.R`, `code/figures/supplementary_decomposition.R`
   - 스크립트 앞부분의 `ROOT_DIR`을 1·2단계와 같은 폴더로 지정합니다. [그림 1]은 1단계에서 만들어지는 `metric_iteration_all.rds`를, 보충 그림은 `predictions/` 폴더를 사용합니다(용량 문제로 저장소에는 포함하지 않음).

## 인용

논문이 게재되면 서지 정보를 추가할 예정입니다.
