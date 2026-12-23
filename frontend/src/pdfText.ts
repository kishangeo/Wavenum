// Labels of PDF figures. Author: Kishan Tiwari
// The built-in PDF fonts hold Windows-1252 characters only. Superscripts and subscripts are drawn as small shifted
// digits, Greek letters with the built-in Symbol font, the minus sign as an en dash (same look and width).
const SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻', SUB = '₀₁₂₃₄₅₆₇₈₉₊₋', SMALL = '0123456789+–'
const GREEK = 'αβγδεζηθικλμνξοπρστυφχψωΑΒΓΔΕΖΗΘΙΚΛΜΝΞΟΠΡΣΤΥΦΧΨΩς∆', SYMBOL = 'abgdezhqiklmnxoprstufcywABGDEZHQIKLMNXOPRSTUFCYWVD'
const WIN = /[\x00-\x7f\xa0-\xff€‚ƒ„…†‡ˆ‰Š‹ŒŽ‘’“”•–—˜™š›œžŸ]/
type Part = { text: string; kind: 'plain' | 'sup' | 'sub' | 'greek' }

/** Split a label into parts the built-in PDF fonts can draw; `bad` lists the characters they cannot. */
export function pdfParts(s: string) {
  const parts: Part[] = [], bad: string[] = []
  const put = (text: string, kind: Part['kind']) => {
    const last = parts[parts.length - 1]
    if (last?.kind === kind) last.text += text
    else parts.push({ text, kind })
  }
  const small = (t: string, set: string) => [...t].map(c => SMALL[set.indexOf(c)] ?? c).join('')
  // a run such as ⁻¹ or ²·⁵⁺ goes up as a whole
  for (const t of s.replace(/[−‐‑]/g, '–').replace(/[\u2002-\u200a\u202f]/g, '\xa0').replace(/[\u200b-\u200f\ufeff]/g, '').match(/[⁰¹²³⁴-⁹⁺⁻](?:[⁰¹²³⁴-⁹⁺⁻·]*[⁰¹²³⁴-⁹⁺⁻])?|[₀-₋]+|[^]/gu) ?? []) {
    if ([...t].every(c => WIN.test(c))) put(t, 'plain') // also a lone ² or °
    else if (SUP.includes(t[0])) put(small(t, SUP), 'sup')
    else if (SUB.includes(t[0])) put(small(t, SUB), 'sub')
    else if (GREEK.includes(t)) put(SYMBOL[GREEK.indexOf(t)], 'greek')
    else bad.push(t)
  }
  return { parts, bad }
}
