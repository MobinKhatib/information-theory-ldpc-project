# Information Theory LDPC Project

This repository contains a MATLAB-based project for the Information Theory course, focused on **LDPC-coded transmission over an AWGN channel**.

The project studies the performance of Low-Density Parity-Check codes using 16-QAM modulation, min-sum decoding, BER simulations, LLR quantization, and multimedia/audio transmission.

## Project Overview

The project analyzes two LDPC parity-check matrices with different code rates and structural properties:

- `H_1008_504.mat` — LDPC matrix with rate R = 1/2
- `H_1056_176.mat` — LDPC matrix with rate R = 5/6

The main goal is to compare the reliability and efficiency of the two LDPC configurations and evaluate their performance against an uncoded 16-QAM transmission over an AWGN channel.

## Main Tasks

### Task 1 — LDPC Matrix Analysis

The first task extracts the main structural properties of the provided parity-check matrices, including:

- Matrix size
- Codeword length
- Number of information bits
- Code rate
- Variable-node and check-node degree distributions
- Regularity / irregularity of the Tanner graph

Main file:

- `task1_matrix_analysis.m`

### Task 2 — BER Performance with Min-Sum Decoding

This task evaluates the BER performance of the two LDPC codes over an AWGN channel using:

- 16-QAM modulation
- Soft demodulation
- Min-sum LDPC decoding
- BER vs. Eb/N0 comparison
- Coding gain estimation with respect to uncoded transmission

Main file:

- `task2_ber_min_sum.m`

### Task 3 — LLR Quantization and Saturation

This task studies the effect of finite-precision LLR representation on LDPC decoding performance.

It investigates:

- 5-bit LLR quantization
- Different LLR saturation levels
- Performance degradation with fewer LLR bits
- Comparison between unquantized, 5-bit, 4-bit, and 3-bit LLRs

Main file:

- `task3_llr_quantization.m`

### Task 4 — Audio Transmission

The final task applies the best LDPC configuration to a multimedia transmission example.

An audio file is converted into a bitstream, transmitted through an AWGN channel, and reconstructed at the receiver. The LDPC-coded result is compared with an uncoded transmission.

Main file:

- `task4_audio_transmission.m`

The comparison shows the practical benefit of LDPC coding for reliable multimedia transmission.

## Repository Structure

```text
.
├── audio_outputs/
├── figures/
├── results/
├── audio_sample.wav
├── H_1008_504.mat
├── H_1056_176.mat
├── task1_matrix_analysis.m
├── task2_ber_min_sum.m
├── task3_llr_quantization.m
├── task4_audio_transmission.m
├── info_theory_report.pdf
└── README.md
