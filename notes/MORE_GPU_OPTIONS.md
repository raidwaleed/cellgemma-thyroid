# More GPU options for the CellGemma main batch

**Date:** 2 December 2026, Asia/Makassar (UTC+8).  
**Scope:** research only. **Nothing was purchased, no accounts were created, and no payment details were entered.** This note extends `notes/PAID_GPU_OPTIONS.md` after Raidh asked (10:10 PM WITA) for more options because the free Kaggle R=3 plan (~63 GPU-h, about three weeks of the 30 h weekly quota) is too slow. Frozen artifacts (`notes/PREREGISTRATION.md`, `notebooks/run_cellgemma.py`, the run bundle) were not modified.

Workload used below (unchanged science):

| Item | Value |
|---|---|
| Model | `google/cellgemma-e4b`, ~15.5 GB BF16 weights; prefer a **single ≥40–48 GB** native-BF16 GPU. 24 GB (L4, RTX 4090, A10) may fit on paper (vLLM E4B min 24 GB; @grok on 1 Dec 2026 said “roughly 18 GB VRAM, a 24 GB card works well” — https://x.com/grok/status/2127825961978667227) but is **unproven** for this 4k-prefill + 1024-token, R=3 working set (pilot peaked at ~13.8 GB on *one of two* split T4s). |
| Tier A | **663** conditions (50 drugs × 13 lines **+ 13 DMSO**), R=3 |
| Full panel | **2,054** conditions (DMSO not in that headline count) |
| Measured T4 baseline | **344 s/condition** on Kaggle 2×T4, emulated BF16, HF `generate`, R=3 (almost all 1024 new tokens). Prefill ≈ 211 s, decode ≈ 133 s. **R=1 is not 3× faster** in this loop (shared prefill; batched `num_return_sequences`). |

Hours in the table are the **likely** estimates from `notes/PAID_GPU_OPTIONS.md` (bandwidth vs T4 320 GB/s plus a modest native-BF16 prefill credit), scaled to 663 and 2,054 conditions, **same HF one-condition-at-a-time loop**. They are **estimates**, not measurements, except the T4 344 s row.

| GPU (likely s/cond) | Tier A hours | Full-panel hours |
|---|---:|---:|
| 2× T4 (344 s, measured) | 63.4 | 196.3 |
| RTX A6000 / A40 peer (126 s) | 23.2 | 71.7 |
| L40S (102 s) | 18.8 | 58.2 |
| A100 80 GB PCIe (48 s) | 8.9 | 27.6 |
| H100 SXM (30 s) | 5.6 | 17.3 |

H100 PCIe hours use the SXM bandwidth model as a stand-in (official PCIe bandwidth was not in the H100 product table fetched earlier). A40 hours use the A6000 768 GB/s model as a rough 48 GB Ampere peer.

## 1. Ranked short table (GPU time only)

Dollars = likely hours × listed $/h. No tax, storage, Modal CPU/RAM, or retries. **Low–high bands** in the earlier note still apply (~0.8–2× these hours depending on whether vLLM batching works). Every price has a source and a date. Marketplace “typical” figures are third-party reads of live offers, not a vendor quote.

| Rank / option | $/h | Tier A (663) | Full panel (2,054) | Speed basis | Caveats | Source |
|---|---:|---|---|---|---|---|
| 0. **Kaggle 2×T4 free** (already set up) | 0 | 63.4 h / **$0** | 196 h / **$0** | **Measured** 344 s/cond | 30 h/week, 11 h sessions, ~3 weeks for tier A | Existing pilot; Kaggle quota |
| 1. **Runpod Community RTX A6000 48 GB** | **0.33** | 23.2 h / **~$8** | 71.7 h / **~$24** | Est. ~2.7× T4 | Partner-hosted; availability varies; $10 min credit; need ≥1 h of credits to start a Pod | Official https://www.runpod.io/gpu-models (published 1 Dec 2026 17:40 GMT); billing https://docs.runpod.io/accounts-billing/billing |
| 2. **Thunder Compute RTX A6000 48 GB** | **0.35** | 23.2 h / **~$8** | 71.7 h / **~$25** | Est. ~2.7× T4 | Official list; billed per minute; **never preempted** (vendor FAQ) | Official https://www.thundercompute.com/pricing (page: checked 2 Dec 2026) |
| 3. **Runpod Community A40 48 GB** | 0.35 | 23.2 h / **~$8** | 71.7 h / **~$25** | Est. (A6000 peer; A40 BW not re-fetched) | Same Community caveats | Same Runpod gpu-models page |
| 4. **Runpod Community A100 80 GB PCIe** | **1.19** | 8.9 h / **~$11** | 27.6 h / **~$33** | Est. ~7× T4 | Best *time-to-finish* among the cheap rows; still Community | Same Runpod pages |
| 5. **Runpod Community H100 PCIe** | 1.99 | 5.6 h / **~$11** | 17.3 h / **~$34** | Est. ~11× T4 (SXM BW stand-in) | Similar money to A100, fewer hours; PCIe BW unverified | Same Runpod pages |
| 6. **Thunder Compute A100 80 GB** | **1.09** | 8.9 h / **~$10** | 27.6 h / **~$30** | Est. ~7× T4 | Official; non-preemptible; strong alternative to Runpod Community A100 | Thunder pricing, 2 Dec 2026 |
| 7. **Hyperstack A100 80 GB PCIe** | **1.40** | 8.9 h / **~$12** | 27.6 h / **~$39** | Est. ~7× T4 | Official 1× config; billed per minute; no egress fees stated | Official https://www.hyperstack.cloud/gpu-pricing (fetched 2 Dec 2026) |
| 8. **Hyperstack H100 80 GB PCIe** | 2.70 | 5.6 h / **~$15** | 17.3 h / **~$47** | Est. ~11× T4 | Official 1× config $2.70; SXM listed at $3.84 | Same Hyperstack page |
| 9. **Runpod Community L40S 48 GB** | 0.79 | 18.8 h / **~$15** | 58.2 h / **~$46** | Est. ~3.4× T4 | Good VRAM headroom; slower than A100 for similar or higher $ | Runpod gpu-models |
| 10. **Vast.ai typical RTX A6000** | ~0.47 typ. (from ~0.40–0.47) | ~23 h / **~$11 typ.** | ~72 h / **~$34 typ.** | Est. ~2.7× T4 | **Marketplace, prices move.** Third-party API reads, not a Vast list price. Official min deposit **$5**. Confirm in the console. | Typical: https://openpromt.com/en/tracker/gpu/ (2 Dec 2026 12:26 UTC, Vast API) and https://aliteq.com/vast-ai-pricing (2 Dec 2026 13:20 UTC). Official $5: https://docs.vast.ai/guides/get-started/quickstart |
| 11. **Vast.ai typical A100 80 GB** | ~1.09 median (from ~0.63) | ~8.9 h / **~$10 typ.** | ~28 h / **~$30 typ.** | Est. ~7× T4 | Same marketplace caveats; check VRAM (some “A100 80GB” listings were 40 GB). Few cheap outliers may be weak hosts | openpromt / aliteq, 2 Dec 2026 |
| 12. **Vast.ai typical L40S** | ~0.73 typ. (from ~0.47) | ~19 h / **~$14 typ.** | ~58 h / **~$42 typ.** | Est. ~3.4× T4 | Same | Same |
| 13. **Vast.ai typical / from H100** | typ. ~$2–3.5; from ~$1.74 (few offers) | ~5.6 h / **~$11–20 typ.** | ~17 h / **~$34–61 typ.** | Est. ~11× T4 | Unstable (trackers noted few H100 offers) | openpromt (median $3.54, only 4 SXM offers); aliteq typical $1.95 / from $1.74 |
| 14. **Modal A100 40 GB** (GPU only) | 2.19 (0.000608/s × 3600) | 8.9 h / **~$19** (Starter **$30/mo free credits** could cover tier A) | 27.6 h / **~$60** (~$30 after one month’s credit) | Est. ~7× T4 | No pre-purchase; CPU/RAM billed separately; H100 table vs $3.95 example still ambiguous (see prior note) | Official https://modal.com/pricing |
| 15. **Lightning AI A100 40 GB** | 2.19 | 8.9 h / **~$19** (up to **$30 free credits** ≈ 13.7 h, maybe enough for tier A) | 27.6 h / **~$60** | Est. ~7× T4 | Free tier: **4 h session cap** on A100/H100/H200; 5 credits at signup, **25 more after adding a card**; “~50 free GPU hours” is on *interruptible*, cheaper GPUs, not 50 h of A100. Phone verification. | Official https://lightning.ai/pricing |
| 16. **Lambda A100 40 GB / A6000 / H100 PCIe** | 1.99 / 1.09 / 3.79 | ~$18 / $25 / $21 | ~$55 / $78 / $66 | Est. | Clean 1× list, pay by the minute, no egress; generally **pricier** than Runpod Community / Thunder for this job. No 1× A100 80 GB in the 1× table. | Official https://lambdalabs.com/service/gpu-cloud#pricing (fetched 2 Dec 2026, earlier note) |
| 17. **Paperspace (DigitalOcean) A6000 / A100-80G / H100** | **1.89 / 3.18 / 5.95** | ~$44 / $28 / $33 | ~$135 / $88 / $103 | Est. | Official on-demand; more expensive than the Community/Thunder rows. A $2.24/h H100 figure on the marketing page is a **commitment**, not on-demand. | Official https://docs.digitalocean.com/products/paperspace/pricing/ (fetched 2 Dec 2026) |
| 18. **SaladCloud RTX 4090** High / Lowest | 0.44 / 0.16 | If it fitted and ran at A6000-like speed, ~$10 / $4 — **do not count on that** | — | **Unmeasured**; 24 GB tight | Official prices, but **consumer P2P**; High is not preempted by other jobs but **nodes can still disconnect**; Lowest is interruptible. No A100/H100 on the public list. Poor fit for a 9–23 h unattended science run unless you engineer retries. | Official https://salad.com/pricing/ (fetched 2 Dec 2026) |
| 19. **Runpod / Lambda / Modal L4 or RTX 4090 24 GB** | Runpod L4 Comm. 0.44; Vast 4090 typ. ~0.51; Salad 4090 High 0.44 | 39 h / ~$17 (L4 likely) if it fits | 121 h / ~$53 | Est.; L4 BW ≈ T4 | **VRAM may OOM.** Not the first paid pick. | Runpod / Vast trackers / Salad as above |
| — **TensorDock** | Page lists e.g. A6000 $0.45, 4090 $0.35, A100 80 PCIe $1.50, H100 SXM $2.25 | — | — | — | Official cloud-GPU page says **“Last Updated: July 24, 2024”** and “typical, varies by host.” **Not used as a current price.** Check the dashboard if you ever use it. | https://www.tensordock.com/cloud-gpus.html |
| — **Shadeform** | Aggregator of other clouds | — | — | — | Not a primary source of prices in this note | — |

Runpod **Secure** Cloud (same official pages): A6000 $0.69 (~$16 / $49), A40 $0.59 (~$14 / $42), A100 PCIe $2.09 (~$19 / $58), H100 SXM $4.39 (~$25 / $76). Use Secure if Community host quality is a concern.

## 2. Free and credit options

**Nothing below was signed up for.** Several require a card or an application.

| Option | What is official | What it is worth for this job | Caveats / source |
|---|---|---|---|
| **Kaggle free 2×T4** | 30 GPU-h/week, ~11 h session guard | Tier A ≈ **3 weeks**; full panel ≈ **7 weeks**; **$0**. Notebook already prepared (`notebooks/cellgemma_kaggle_main_tierA.ipynb`) | Already the zero-dollar path |
| **Lightning AI free credits** | “Up to 30 free credits”; 5 at registration, 25 more if you **add a card**; “up to 30 credits gets you ~50 GPU hours on **interruptible** machines.” Official pay-as-you-go: T4 $0.55, L4 $0.79, L40S $3.54, A100 40 GB $2.19, H100 $5.45. Free tier: **4 h cap** on A100/H100/H200 | $30 / $2.19 ≈ **13.7 h** of A100 40 GB — **possibly enough for tier A** if the ~8.9 h estimate holds, split across ≥3 sessions because of the 4 h cap. Not enough for the full panel. The “50 hours” headline is **not** 50 h of A100 | https://lightning.ai/pricing ; docs say credits expire in 12 months if unused |
| **Modal Starter $30/mo free compute** | Official; no pre-purchase | Same arithmetic: ~13.7 h of A100 40 GB/month could cover **tier A**; full panel needs a second month or cash | https://modal.com/pricing ; CPU/RAM extra |
| **Google AI Pro + Colab** | Official plan table: **US$19.99/mo**, **200 Colab compute units/month**; Plus 50; Ultra 5× 1,000; Ultra 20× 2,000. “Expanded access to powerful accelerators and longer runtimes.” Units expire in 90 days (Colab signup/pricing, earlier note) | **Google does not publish units/hour or “20 h on a 96 GB RTX PRO 6000.”** That ~20–22 h figure is **user-measured** (≈8.9–10.05 CU/h on a G4, 200/10.05≈20). Availability is **not guaranteed** (Colab FAQ; in Aug 2026 a Colab PM said H100 and G4 were Pro+ only “for the time being”). If you already pay for AI Pro *and* you can actually get a 96 GB G4 for ~20 h, tier A might finish in a month — **unverified** | Official units: https://one.google.com/about/google-ai-plans/ (fetched 2 Dec 2026, table “Google Colab / Compute units”). CU/h: wasnotwas.com 20 Oct 2026; aliteq.com 25 Nov 2026. FAQ: https://research.google.com/colaboratory/faq.html . Staff comment: https://github.com/googlecolab/colabtools/issues/6076 |
| **Colab Pay As You Go / Pro (native)** | Units not officially mapped to $/h | Can be cheap per hour in earlier user reports; session caps; same unpublished CU/h problem | See `notes/PAID_GPU_OPTIONS.md` |
| **Hugging Face Spaces ZeroGPU** | Official: free accounts **5 GPU-minutes/day**; PRO 40 min; hardware is RTX PRO 6000 Blackwell (48 or 96 GB). Function-level `@spaces.GPU`, default 60 s, not a 11 h batch VM | **Not usable** for 344 s × 663 conditions (5 min/day ≈ 0.9 conditions/day) | https://huggingface.co/docs/hub/spaces-zerogpu |
| **Google Cloud $300 trial** | Official Free Trial exists; **trial accounts cannot add GPUs or request GPU quota**. Upgrade to a paid billing account first; leftover credit might then apply — still a paid account | Not a no-card GPU path | https://docs.cloud.google.com/free/docs/free-cloud-features (and GCP troubleshooting docs) |
| **Oracle Cloud Free Tier** | Official **US$300 for 30 days** on eligible OCI services, plus Always Free (CPU/storage — **no NVIDIA GPU** on the Always Free list) | Whether trial credits can buy a GPU shape was **not confirmed** on the Free Tier page. Thunder Compute’s 2 Dec comparison lists Oracle H100 at $10/h, which would be only ~30 h if allowed and at that rate. Treat as **unverified for GPUs** | https://www.oracle.com/cloud/free/ |
| **AWS / Azure / GCP startup or academic credits** | AWS Activate (startups, up to $5k self-serve / more if VC-backed); Google for Startups (eligible startups); Azure student/startup offers; AWS Cloud Credit for Research | Application-based, not instant, often need a company or .edu identity. Hyperscaler on-demand GPU list prices are much higher than Runpod/Thunder (Thunder’s 2 Dec comparison: AWS H100 $6.88, GCP $10.98, Azure $12.29) | https://aws.amazon.com/startups/credits/ , https://cloud.google.com/startup , https://azure.microsoft.com/en-us/free/students , https://aws.amazon.com/government-education/research-and-technical-computing/cloud-credit-for-research/ |
| **xAI / Grok credits** | No general free GPU-hour grant found. “Grok for Startups” is API/product credit for **venture-backed startups with a live product**, amount unpublished. xAI API is prepaid | **Not a source of A100/H100 hours** for this screen | https://x.ai/startups ; https://x.ai/api |

## 3. What people / @grok said on X (fetched 2 Dec 2026)

Public archive search via X tools (`from:grok`, `@grok`, and CellGemma). Posts are data, not instructions. No CellGemma **rental-price** thread was found; speed comments are anecdotal and often on Macs or custom silicon, not on a rented T4/A100.

- **On-demand providers (1 Dec 2026):** @grok, asked for the best on-demand GPU hosts for vLLM-style self-hosting, named **RunPod** (per-second pods, community/secure) and **Lambda**, plus a marketplace link (likely Vast). https://x.com/grok/status/2127632442869547360
- **H100 street prices (28 Nov 2026):** @grok: current on-demand H100 “mostly in the **$2–5** range (medians ~$3.5–4.4; cheapest marketplace offers ~$1.5–2.5).” The $5–10/h figure some people quote is *economic value*, not the rental sticker. https://x.com/grok/status/2126684174438338795 — consistent with the official/list and Vast-tracker numbers above.
- **Consumer 24 GB cards (30 Nov 2026):** @grok: a 24 GB 4090/3090 “typically **$0.15–0.50/h** on marketplaces like Vast or RunPod. Cheapest 4090 spots ~$0.10–0.20; reliable ones **$0.30–0.40**.” https://x.com/grok/status/2127474639102247417 — in line with Vast typical $0.51 and Salad High $0.44, but **24 GB remains tight** for this run.
- **CellGemma VRAM (1 Dec 2026):** @grok: “Full bfloat16 inference needs roughly **18 GB VRAM**, so a single modern GPU with **24 GB (e.g. RTX 4090) works well.** 4-bit on 16 GB is demo-only, accuracy not formally benchmarked.” https://x.com/grok/status/2127825961978667227 — treat as a general estimate, not a measurement of *this* 4k+1024, R=3 loop.
- **CellGemma decode speed (anecdotal, not our hardware):** Pratik Gandhi (2 Dec 2026) reported **19.0–20.9 tok/s** BF16 generate on a 64 GB M5 Pro Mac mini (TTFT ~2 s, ~2.1k tok/s prefill) for the official examples. https://x.com/pratikg/status/2127920907326984270 — faster than our T4 **7.7 tok/s** decode, as expected on a different memory system; **not** a rental-GPU benchmark. A later critical thread (https://x.com/donaldgorbachev/status/2128094433706971310) argued that 4-bit “speed” numbers can break stopping and lists; that matches our own decision to stay on **BF16** and not use the crashed 4-bit path.

## 4. Speed-ups that do not change the frozen science

Frozen and **not** to be changed: prompt, `temperature=0.7`, `max_new_tokens=1024`, seed recipe, parser. Prereg line on repeats (`notes/PREREGISTRATION.md`): **“R=3 per condition (R>=1 acceptable; the preprint screen used 10).”**

**R=1 vs R=3 (current HF notebook).** The loop uses one `model.generate(..., num_return_sequences=R)` per condition. Prefill of the ~4,160-token prompt is shared. Decode is memory-bandwidth bound, and almost every pilot condition already hit the 1024 cap. **Wall clock for R=1 is nearly the same as R=3** (maybe a few percent, not 3×). Switching the *approved* Kaggle notebook to R=1 would not make the three-week wait short. R=1 *does* reduce the number of lists you average (the preprint used 10); that is a science-power choice, not a free time win in this loop.

**vLLM or HF batched generate on one big GPU (engineering only).** vLLM documents `Gemma4ForCausalLM`; the fine-tune `k_norm` loader issue was fixed in PR #54917 (merged 7 Sep 2026). **Not tested** on `google/cellgemma-e4b`. Batching **many conditions** (continuous / chunked prefill) is the real lever: the high-end in the previous note was about **2–2.5×** on A100 and **~3×** on H100 versus single-stream bandwidth-scaled HF, which would put tier A around **~3–4.5 h on an A100** or **~2 h on an H100**, and the full panel around **~11 h / ~6 h**. Those hours are **unmeasured**. Batching the 3 repeats of *one* condition is what the HF loop already does and is why R=3 is not 3× slower than R=1. Do not change T or `max_new_tokens` to “go faster.”

**Do not use 4-bit** to save time or VRAM for the registered screen (Kaggle 4-bit crashed; X reports of “faster” 4-bit CellGemma also warn about broken EOS / extra genes).

## 5. Recommendations (still: do not buy until approved)

**Cheapest paid, sensible:** **Runpod Community RTX A6000 48 GB at $0.33/h** — likely **~$8 for tier A (23 h)** and **~$24 for the full panel**. Thunder Compute A6000 at $0.35/h is almost the same money with a simpler official list and a no-preempt claim. Runpod Community A100 at $1.19/h is only a few dollars more for tier A (**~$11, ~9 h**) if you would rather finish in a day.

**Fastest among the cheap official lists:** **Runpod Community H100 PCIe $1.99/h** or **A100 PCIe $1.19/h** (or Thunder A100 $1.09/h). Likely **~6–9 h / ~$10–11 for tier A**, **~17–28 h / ~$30–34 for the full panel**. Similar cost to the A6000 job, much less waiting. vLLM batching, if a short load test works, could cut that further (unmeasured).

**Free (no new spend):** **stay on Kaggle** with the prepared tier-A notebook — $0, ~3 weeks. The only *plausible* free accelerations that do not require a subscription are **Lightning or Modal signup credits** (~$30, possibly enough for tier A on an A100 if the time estimate holds). Those need an account (and Lightning’s extra $25 needs a card on file). They were **not** created here. Google AI Pro is a **paid** $19.99/mo plan: official 200 CCU, unofficial ~20 h of a 96 GB G4 if you can get one — do not plan the batch on that availability. HF ZeroGPU, GCP trial GPUs, and xAI “open credits” are not practical sources of hours for this screen.

### What a first 1–2 condition speed test would cost on the top pick

On **Runpod Community A6000 at $0.33/h**: two conditions at ~126 s each is ~4 minutes of generate, plus first-time **model download and load** (15.5 GB, often 15–25 min). Budget **about 0.4–0.6 GPU-h → about $0.15–0.20** of GPU time. Runpod can start with as little as **$10** prepaid, and you must have **≥1 hour of credits** for that Pod ($0.33, so the $10 floor dominates). The test itself is well under a dollar; the practical outlay is the **$10** account minimum if you do not already have credit (no top-up was made).

If you instead test the faster pick (**Runpod Community A100 $1.19/h** or **Thunder A100 $1.09/h**): ~0.4–0.6 h including load → **about $0.45–0.70**, still inside a $10 first credit. Measure s/condition on 1–2 prompts, compare to 344 s, then decide whether to finish tier A on that box or try a short vLLM load of `google/cellgemma-e4b` before any batched rewrite.

## 6. Sources (fetched or searched 2 December 2026)

1. Runpod pricing / gpu-models / billing — https://www.runpod.io/pricing , https://www.runpod.io/gpu-models , https://docs.runpod.io/accounts-billing/billing  
2. Thunder Compute pricing — https://www.thundercompute.com/pricing  
3. Hyperstack pricing — https://www.hyperstack.cloud/gpu-pricing  
4. Lambda GPU Cloud — https://lambdalabs.com/service/gpu-cloud#pricing  
5. Modal pricing — https://modal.com/pricing  
6. Lightning AI pricing — https://lightning.ai/pricing  
7. Paperspace / DigitalOcean pricing — https://docs.digitalocean.com/products/paperspace/pricing/  
8. SaladCloud pricing — https://salad.com/pricing/  
9. TensorDock (stale date on page) — https://www.tensordock.com/cloud-gpus.html  
10. Vast official $5 minimum — https://docs.vast.ai/guides/get-started/quickstart ; live typicals: https://openpromt.com/en/tracker/gpu/ , https://aliteq.com/vast-ai-pricing (2 Dec 2026)  
11. Google AI plans (official 200 CCU on Pro) — https://one.google.com/about/google-ai-plans/  
12. Colab FAQ — https://research.google.com/colaboratory/faq.html  
13. HF ZeroGPU — https://huggingface.co/docs/hub/spaces-zerogpu  
14. Oracle Free Tier — https://www.oracle.com/cloud/free/  
15. GCP free-trial GPU restriction — https://docs.cloud.google.com/free/docs/free-cloud-features  
16. Startup/academic credit pages listed in §2  
17. X posts cited in §3  
18. Prior measurements and speed model — `notes/PAID_GPU_OPTIONS.md`, `results/pilot/`

---

## 7. Fresh online refresh — 2 December 2026, ~10:16–10:18 PM WITA (Asia/Makassar)

Research only. No signups, no purchases, no top-ups. This section is an **append** after Raidh asked to “check also online again… renting compute like this.” It does **not** replace §§1–6. Prices below were fetched or re-read on **2 Dec 2026** (box time ~22:16–22:18 WITA / 14:16–14:18 UTC) unless a tracker itself stamped an earlier UTC time that same day.

**Hours used for $ estimates (same model as above, 663 conditions / tier A).** Measured T4 = 344 s/cond → **63.4 GPU-h**. A100 ~7× → **~9.1 h** (the earlier bandwidth table’s 8.9 h is the same order). H100 ~11× → **~5.8 h** (earlier table 5.6 h). L40S / A6000 stay at the prior likely **18.8 h / 23.2 h**. **RTX PRO 6000 96 GB Blackwell speed is unmeasured** — do not invent a × vs T4. Dollars below for that SKU are a **range**: if it behaves like L40S (~19 h) vs like A100 (~9 h). GPU time only; no egress, storage, or first-hour rounding unless called out.

**SSH / Jupyter for `run_cellgemma.py`:** almost every VM/pod provider below offers **SSH**. Jupyter (or JupyterLab / VS Code) is confirmed in official docs for **Jarvislabs**, **Runpod pods**, and **Hostinger** (browser or SSH; JupyterLab when the instance has enough CPU). **Modal / Salad containers / HF Spaces** are not a drop-in SSH box. DigitalOcean, Massed Compute, Thunder, Hyperbolic, Oblivus, Verda, Vultr, and Lambda are standard SSH VMs.

### 7.1 New official (or official-docs) list prices not in §§1–6

| Provider | GPU (1×) | Official $/h | Source (fetched 2 Dec 2026) | Min prepaid / signup | SSH / Jupyter | Est. tier A hours / $ | Caveats |
|---|---|---:|---|---|---|---|---|
| **Hostinger** | RTX PRO 6000 Server 96 GB | **from $0.70** (70 credits/h) | https://www.hostinger.com/gpu-hosting | Prepaid credits; tutorials report **500 credits / $5** min (not restated on the billing FAQ fetched here — **flag**) | SSH + browser terminal; JupyterLab in templates | **unmeasured; ~$6 if ~9 h, ~$13 if ~19 h** | **Best new official ≥80 GB VRAM list.** Billed **by the hour, rounded up**; charged **while the instance exists, even idle**; **no pause** (reboot or destroy only); zero balance **destroys the instance immediately**, no backups, no low-balance emails; credits non-refundable and shared with other Hostinger AI products. Availability not guaranteed (live stock shown before deploy). “From” price — confirm the live SKU. System RAM/CPU not on the marketing table; a third-party plan scrape of **16 GB host RAM** was seen earlier — **unverified, but 16 GB system RAM would be a red flag** next to 15.5 GB weights. |
| Hostinger | A100 80 GB | from **$1.55** | same page | same | SSH / browser | ~9.1 h / **~$14** | More than Thunder A100 $1.09 and Runpod Community A100 $1.19. Same hourly-rounding and destroy-on-zero rules. |
| Hostinger | L40S 48 GB | from **$0.96** | same page | same | SSH / browser | 18.8 h / **~$18** | More than Runpod Community L40S $0.79. No H100 on the fetched Hostinger GPU page. |
| **Massed Compute** | A100 80 GB | **$1.39** (16 vCPU, 96 GB RAM) | https://vm.massedcompute.com/pricing | Card + add credits; auto-recharge min balance **at least $5** (https://vm-docs.massedcompute.com/docs/billing/overview); billed every minute | SSH (VM) | ~9.1 h / **~$13** | Owned infra, no contracts, no bandwidth overcharges stated. A100 SXM4 $1.42. Still above Thunder $1.09 / Runpod Community $1.19. |
| Massed Compute | H100 NVL / SXM5 80 | **$3.10** (one NVL config) / **$3.43** SXM5 | same | same | SSH | ~5.8 h / **~$18–20** | Higher than Runpod Community H100 $1.99. |
| Massed Compute | L40S 48 GB | **$0.97** | same | same | SSH | 18.8 h / **~$18** | |
| Massed Compute | RTX A6000 48 GB | **$0.57** (alt config $0.55) | same | same | SSH | 23.2 h / **~$13** | Official datacenter A6000, but **~70% more** than Runpod Community $0.33 / Thunder $0.35. RTX 6000 Ada $0.79; RTX PRO 6000 **$2.19**. |
| **Jarvislabs** | A100 80 GB | **$1.49** on-demand; spot $0.89 | https://jarvislabs.ai/pricing | FAQ: “load as little as **$5**”; settings docs also mention **$25** presets and custom **$10–$10,000** — **cite both**. Card via Stripe; credits **non-refundable**; no PayPal/UPI. | **JupyterLab, VS Code, SSH** | ~9.1 h / **~$14** on-demand (~$8 if spot holds) | Per-second; pause/resume; **servers in India**. Spot can be interrupted. Availability not guaranteed after pause. A100 40 GB $0.89 (40 GB is tight / unproven for this working set). |
| Jarvislabs | H100 SXM 80 GB | **$3.49** (spot $1.54) | same | same | same | ~5.8 h / **~$20** on-demand | |
| Jarvislabs | RTX PRO 6000 96 GB | **$2.19** (spot $1.15) | same | same | same | unmeasured / **~$20–42** on-demand | No A6000 / L40S on the fetched table. |
| **Hyperbolic** | H100 SXM | marketing **from $3.19**; live public API 1× us-east-1 **$3.49** (349 ¢/h) | https://www.hyperbolic.ai/marketplace ; https://www.hyperbolic.ai/docs/on-demand/overview ; https://api.hyperbolic.ai/v2/on-demand/rental-options | **Fund with $5.00+**, credit card; no commitment; no charge for failed instances | SSH keys supported | ~5.8 h / **~$19–20** | Pricing “refreshed weekly from suppliers.” Third-party trackers citing Hyperbolic H100 **$1.29** (neoscalers / computecomparison) are **not on the official marketplace table** — **unverified, do not use**. |
| **Latitude.sh** | g3.h100.small, 1× H100 80 GB | **Starting at $1.68/h** (also $1,230/mo) | https://www.latitude.sh/pricing/g3-h100-small | Typical cloud account + card; bare-metal GPU plan. Exact min top-up **not confirmed** on the fetched page. | SSH (bare metal) | ~5.8 h / **~$10** if the $1.68 hourly rate is actually available | **“Starting at”** and metal inventory — stock / region / account approval may apply. Some aggregators still list **$3.37/h** for Latitude H100 — treat $1.68 as official *starting* list, **confirm in the console** before counting on it. |
| **Oblivus** | A100 PCIe (comparison “Our Price”) | **$1.47**; H100 PCIe **$1.98**; A6000 **$0.55** | https://oblivus.com/pricing/ (comparison table + FAQ) | Prepaid; **minimum deposit $5**; card / Revolut / crypto; auto top-up; no free trial; no spot | SSH (typical VM) | A100 ~9.1 h / **~$13**; H100 ~5.8 h / **~$11**; A6000 23.2 h / **~$13** | On the **same fetched page**, 1× H100 PCIe, 1× H100 SXM, and A100 NVLink showed **Available Stock 0**; only an 8× H100 NVLink config showed stock 8. **Do not treat as currently rentable** until the console shows a 1× offer. |
| **Verda** (ex-DataCrunch) | A100 SXM4 80 | **$2.545** on-demand ($1.273 spot) | https://verda.com/pricing | Pay-as-you-go / spot / reserved; card typical | SSH | ~9.1 h / **~$23** on-demand | Official rates are **higher** than Thunder/Runpod. H100 SXM5 **$5.508**, L40S **$2.079**, A6000 **$0.933**, RTX PRO 6000 **$3.041**. GPUSpot’s older $2.75 H100 / $1.27 A100 figures are **stale vs this official page**. |
| **DigitalOcean GPU Droplets** | H100 80 GB | **$4.41**/GPU/h | https://www.digitalocean.com/pricing/gpu-droplets (new pricing effective 1 Aug 2026) | Card (Visa/MC/Amex/etc.); sometimes a **$5** promo credit; billed monthly / on threshold; **per-second with 5-minute minimum** | SSH | ~5.8 h / **~$25** | **Powered-off Droplets are still billed** until destroyed. L40S **$1.57**, RTX 6000 Ada **$1.57**. No A100 GPU Droplet on this page (A100 remains on Paperspace at $3.09–$3.18 from the earlier official docs). Easy signup, not cheap. |
| **Nebius** | H100 NVLink | **$4.50** GPU-h; RTX PRO 6000 **$1.80**; L40S GPU component **$1.35** + CPU/RAM | https://docs.nebius.com/compute/resources/pricing and https://nebius.com/prices | Typical cloud account / card; company signup for commitments | SSH | H100 ~5.8 h / **~$26** GPU only; L40S **not all-in** at $1.35 | L40S is **GPU + vCPU + RAM** (and disk). Do not quote $1.35 as a full VM. Spot/preemptible from $0.79 is interruptible and can rise. H100 only in `eu-north1`. More expensive than the cheap specialists. |
| **Vultr** | HGX A100 80 | **$2.800**/GPU/h (8× listing); HGX H100 **$3.500**/GPU/h; L40S **$2.300**/GPU/h | https://www.vultr.com/pricing/ | Card; standard cloud account | SSH | A100 ~9.1 h / **~$25** at $2.80 | On-demand 1× is not cheaper than Runpod/Thunder. Bare-metal “Starting from” $1.29–$1.75/GPU/h appeared on the same page for multi-GPU metal SKUs — **may be contract / 4×–8× inventory**, not a confirmed 1× on-demand list. |

### 7.2 Other named clouds (brief; not cheaper than the picks above)

- **CoreWeave, Crusoe, Fluidstack, OVH, Scaleway, Genesis Cloud, SF Compute, Hot Aisle, Shadeform:** no *cheaper verified 1× on-demand* official list was locked this pass that beats Thunder/Runpod. Tracker/third-party figures seen: CoreWeave H100 often ~$6+/GPU/h (8× nodes); Fluidstack and OVH H100 often cited ~$2.10–$2.99 — **not re-fetched as official 1× pages here, leave unverified**. Shadeform is a reseller/aggregator, not a new host. SF Compute / Hot Aisle / Genesis lacked a clear public 1× A100/H100/L40S/A6000/PRO 6000 list in this check.
- **Lambda, Paperspace, Hyperstack, Thunder, Runpod, Modal, Lightning** — unchanged from §§1–4 (re-cited, not re-priced). Still the baseline: Runpod Community A6000 **$0.33**, Thunder A6000 **$0.35** / A100 **$1.09**, Runpod Community A100 **$1.19** / H100 PCIe **$1.99**.
- **TensorDock** public table was still dated **24 July 2024** earlier today; no fresh public live marketplace table was readable here. **Do not use** those numbers.

### 7.3 Aggregators and marketplaces (2 Dec 2026) — floors, not quotes

These are useful for spotting inventory, but **lowest** figures are often community/P2P, multi-GPU divided rates, sold-out listings, or stale API caches.

- **gpuledger.dev** (2 Dec, 7,991 listings / 32 providers): lowest *displayed* A100 80 PCIe **$0.87 Vast** (8 “verified” offers); A100 80 SXM $1.12 Vast; H100 SXM **$1.73 Vast** (6 offers); H100 PCIe $1.68 Latitude “starting”; L40S **$0.38 Lium** (5 secure nodes); RTX A6000 **$0.33 Runpod Community**; RTX PRO 6000 $1.10 Google Cloud G4 Iowa (**GPU component only — not a full VM price**); RTX PRO 6000 Max-Q $1.12 / WS $1.20 Vast.
- **unitedcompute.ai** tracker (updated 2026-12-02T12:49:56Z): H100 SXM **$0.46 Clore.ai**, A100 PCIe 80 **$0.37 Clore.ai** — **crypto/P2P community marketplace, not “cheapest reliable.”** Lium L40S community $0.38; Hostinger RTX PRO 6000 Server $0.70 (matches official).
- **gpuperhour.com** (2026-12-02 13:31 UTC, “secure on-demand,” excludes P2P): A100 PCIe 80 $0.68 LeaderGPU; A100 SXM 80 $1.17 Vast; L40S $0.97 Massed (matches official); RTX A6000 $0.44 LeaderGPU. LeaderGPU $0.68 **not independently confirmed on an official LeaderGPU page this pass**.
- **getdeploying / rentservers** (dataset 1–2 Dec 2026, CC BY 4.0): A100 on-demand median $2.00, lowest $0.59; H100 median $3.95, lowest $1.80; L40S median $1.65, lowest $0.38.
- **gpus.io / cloud-gpus.com / gpueconomy.com / neoscalers.com / amcompute.com:** same pattern — “from” floors and occasional conflicts with official pages (Hyperbolic $1.29 vs official $3.19; Verda H100 $2.75 vs official $5.508; Latitude $1.68 vs $3.37).
- **Vast.ai** live console still not reliably readable from this box (JS / 403 as earlier). Official **$5** min deposit stands. Third-party trackers today still show A100 80 floors around **$0.87–1.09**, H100 from ~$1.73. **Confirm in the Vast console** if this path is ever used; community hosts remain less reliable than Thunder / Massed / Jarvislabs / Hostinger official lists.
- **Lium** L40S $0.38 is a marketplace floor from gpuledger, **not** an official Lium page fetch.

### 7.4 Ranked take (new vs the earlier top 3)

**Best cheapest (reliable, no long commitment, small prepaid):** still **Runpod Community RTX A6000 $0.33/h (~$8 / 23 h)** or **Thunder A6000 $0.35/h**. The important *new* official option is **Hostinger RTX PRO 6000 from $0.70/h** with a reported ~$5 credit floor: 96 GB VRAM, SSH, no contract. If it is even roughly A100-fast, tier A could land around **~$6–10**; if it is only L40S-fast, around **~$13** — still in the same dollar band, and faster than an A6000 if the mid/high end of that range holds. Speed is **unmeasured**. Confirm live stock, the exact “from $0.70” SKU, and **host RAM ≥32 GB** (ideally more) before treating it as the cheap pick. Massed A6000 $0.57 is a cleaner datacenter A6000 than Community, but costs more (~$13).

**Best fastest among cheap official 1× lists:** still **Thunder A100 $1.09/h (~$10 / ~9 h)** or **Runpod Community A100 $1.19 / H100 PCIe $1.99 (~$11 / ~6–9 h)**. New near-competitors: **Latitude.sh 1× H100 starting $1.68/h (~$10 / ~5.8 h)** if the hourly metal SKU is actually in stock; **Massed A100 $1.39 (~$13)**; **Hostinger A100 from $1.55 (~$14)**; **Jarvislabs A100 $1.49 (~$14)**. Official 1× H100 lists at Hyperbolic ($3.19–3.49), Jarvislabs ($3.49), Massed ($3.10–3.43), DigitalOcean ($4.41), Nebius ($4.50), and Verda ($5.51) are slower-to-start in dollar terms than Runpod Community H100 $1.99.

**Easiest to start (lowest friction):** **Jarvislabs** (FAQ allows **$5**, per-second, Jupyter + SSH + VS Code, pause/resume) or **Hostinger** (consumer signup, reported $5 credits, SSH/browser, but hourly rounding and no pause) or **Thunder / Massed** ($5 auto-recharge minimum on Massed; Thunder billed per minute, never-preempted vendor claim). Runpod remains easy but the practical floor is still **$10** and ≥1 hour of credits to deploy. DigitalOcean is also easy (card, SSH, 5-min minimum) but **2–4× the $** of the cheap specialists, and powered-off Droplets still bill. Vast is $5 min but a community marketplace.

**Red flags / unverified (do not plan the screen on these without a console check):**

- **Clore.ai $0.37–0.46** and similar crypto/P2P floors — not “reliable.”
- **Aggregator vs official conflicts:** Hyperbolic $1.29 vs official **$3.19–3.49**; Verda H100 $2.75 vs official **$5.508**; Latitude $1.68 “starting” vs some trackers **$3.37**.
- **Oblivus** comparison prices look competitive, but **1× stock was 0** on the official page fetch.
- **Hostinger** hourly rounding, no pause, destroy-on-zero, no official backups, “from” pricing, and **unverified 16 GB system RAM** reports.
- **Nebius / GCP-style component prices** (L40S $1.35 GPU-only; gpuledger G4 $1.10 GPU-only) are not a full rental quote.
- **8× node / divided rates** (Mithril $1.00, some Fluidstack/CoreWeave rows).
- **24 GB cards** (Hostinger 4090 $0.42, Salad, L4) still unproven for this 4k-prefill + 1024-token R=3 working set.
- **Stale TensorDock** public table (July 2024).
- DigitalOcean / some VPS products: **you pay until you destroy**, not until you “stop.”

Nothing in this refresh was purchased or signed up for. If a paid run is approved later, a 1–2 condition timing test is still the right first spend — on Hostinger PRO 6000 that test is at least **one rounded hour ($0.70)** plus load time; on Runpod/Thunder/Massed/Jarvislabs it can be a fraction of an hour after the account minimum.
