# The open wordings, decided 22 December 2026

## What James was asked and what he chose

On 22 December 2026 he asked, in the project chat, to see the open wordings before and after. The six wordings that the final check of the figures set out on 18 December 2026 (`docs/decisions-for-james.md`) were checked against the paper as it built that day: none had been settled by a later change. They were shown to him in the project thread "Prepare captions, key points and Declarations", with the Möbius integral of Definition 2.2 (row A4) and one item found that day, as eight items, each with the present wording, the proposed wording and its reason. The page he read is `pack.md` in this folder, byte for byte the file `/mnt/project-files/2026-12-22-open-wordings/open-wordings.md` attached to that message.

Two items differ from 18 December, and the page says so. Item 6 then proposed "linearly stable" in Tables 1 and 2; since row W15 (20 December 2026) the paper says "positive second variation" where no law of motion is given, so the page proposed that. Item 7, the lettering of Figures 10 and 11, was found that day for the same reason.

A card posted with that message asked him: "Which of the open wordings should go into the paper?" It offered four options, with the first recommended:

- "All eight as proposed, with strand": the word changes are made in one change, checked and built; Figures 11 and 23 get their new lettering in one short Blender session on his PC.
- "Words only, no new pictures": items 1–3, 5, 6, 8 and Figure 10 change; Figures 11 and 23 keep "linearly stable" and "loop".
- "Let me pick item by item".
- "Other (tell me in words)".

At 15:48 he chose **"All eight as proposed, with strand"**.

## What it decides

| Item | Row | What the paper prints |
| --- | --- | --- |
| 1. Caption of Figure 11 | W16 | … as the Michell criterion fails, with a thin frosted circle where the ring was. |
| 2. Caption of Figure 17 | W17 | … for n = 0 to 60, for the circle with Lk = 0 and the circles with Lk = ±1, … with the limit of each as n → ∞ (dashed). |
| 3. Caption of Figure 20 | W18 | … its earlier places (frosted), an orange line its path, and the dashed ring the starting height. |
| 4. Lettering of Figure 23 | W19 | "strand" in place of "loop" |
| 5. Title of Section 7 | W20 | Research Annex: Open Obstructions Towards Fundamental Physics |
| 6. Remark 4.2, Tables 1 and 2 | W21 | the window 3.9478 < λ < 7.1151; "positive second variation" in place of "stable" in Table 1's last heading and three rows of Table 2 |
| 7. Lettering of Figures 10 and 11 | W22 | "positive second variation" in place of "linearly stable" |
| 8. Definition 2.2 | A4 | the Möbius energy written out as the full ordered double integral, with \|γ̇(u)\| \|γ̇(y)\| in the integrand (the tidy the page proposed) |

The window's ends are printed with the formats `ceil4` and `floor4` (and Table 2's with `ceil3` and `floor3`, which print the same digits as before), whose guards stop the build if a printed end falls outside the computed window; the lower end of the Lk = 1 row of Table 2 likewise takes `ceil3`, which prints the same 1.786.

Items 4 and 7, as far as they concern Figures 11 and 23, are Blender pictures and are rendered only on his PC. Until that render the two pictures keep their old lettering; their scripts are changed in the same change as the render, so that the check "figures" never passes a script whose picture was not drawn from it. Both were rendered on his PC that evening, on its graphics card (12 and 9 seconds), and looked at there and in this thread: only the words differ from the pictures before.

## Typography in the same change

The page also said that two section titles broke a word with a hyphen at the line end ("Ques-tion" in Section 6 and "Phys-ics" in Section 7). The section and subsection headings are now set ragged right with no hyphenation. No word changes.
