"""Corrected rule of the computer program, without the city-name error.

Written on 27 December 2026, after both readers had read the returns through another institution. The first rule finds
"Nagoya University" in "Meijo University, Nagoya", because all words of the name stand close together. Changes:
1. The words of the institution that the database assigns to the address are taken out before another one is searched.
2. The words of a name must stand in one part of the address (between commas, semicolons or brackets), or start in one
   part and end at the beginning of the next one ("University of California, San Diego").
3. A match is refused when the address goes on with "of" or "for" ("Shandong University of Finance and Economics" is
   not "Shandong University").
4. When the assigned name contains the whole searched name side by side ("Chiba University Hospital" and "Chiba
   University"), the institution counts as named, unless a word such as medical or technical stands before it
   ("Medical University of Vienna" is not "University of Vienna"). The same holds the other way round.
The rule was adjusted on returns to a former institution and to another region only.
"""

import re

from program import EXTRA, capitals, match, plain, words

KIND = set(
    "medical medicine technical technology agriculture veterinary normal pedagogical polytechnic economic economics open "
    "metropolitan free applied federal catholic autonomous national state women sport sports maritime foreign "
    "international christian".split()
)
ORGANISATION = set("university institute college school academy hospital center polytechnic clinic laboratory".split())
SHORT = r"(?i)\b(univ|inst|dept|hosp|natl|coll|med|sci|technol|res|lab|ctr|cent|acad|dep|fac|sch|sect|div|st|no)\."
PART = re.compile(r"[,;()\[\]/|•·]|\s[-–—]\s|\.\s(?=[A-Z])")


def split(address):
    """words of the address: word, number of the part in which it stands, next word is "of" or "for" """
    s = re.sub(SHORT, r"\1 ", address.replace("#TAB#", " "))
    s = re.sub(r"\b([A-Za-z]{2,7})\.\s?,?\s?(?=(?:of|de|di|for)\b)", r"\1 ", s)
    s = re.sub(r"\b([A-Z])\.(?=\s?[A-Z]\b)", r"\1", s)
    out = []
    for k, part in enumerate(PART.split(s)):
        w = plain(part).lower().split()
        for j, x in enumerate(w):
            following = re.sub(r"[^a-z]", "", w[j + 1]) if j + 1 < len(w) else ""
            out += [(u, k, following in ("of", "for")) for u in words(x)]
    return out


def allowed(position, tokens, side):
    """do the words of a match form a name? position: their places in the address"""
    word, part = [t[0] for t in tokens], [t[1] for t in tokens]
    parts = [part[z] for z in position]
    first, last = min(parts), max(parts)
    if first != last:  # a name may run into the next part, as in "University of California, San Diego"
        start = [z for z in position if part[z] == first]
        if len(set(parts)) > 2 or last - first > 1 or len(position) < 3 or len(start) < 2:
            return False
        if not any(word[z] in ORGANISATION for z in start) or part.count(first) > len(start):
            return False
    end = position[-1]
    if tokens[end][2] and word[end] in ORGANISATION:
        return False
    if side:
        begin = position[0]
        if len(position) < 2 or end - begin != len(position) - 1:
            return False
        if begin > 0 and part[begin - 1] == part[begin] and word[begin - 1] in KIND:
            return False
    return True


def find(names, i, tokens, city=None, strict=True, side=False):
    """places of the best match of institution i, or None; side: the words must stand directly side by side"""
    word = [t[0] for t in tokens]
    best = None
    for name in sorted(names.names.get(i, ())):
        m = match(names, i, name, set(word), city)
        if m is None:
            continue
        wanted, common = m
        window = len(wanted) + (0 if common or side else EXTRA)
        position = [p for p, w in enumerate(word) if w in wanted]
        for a in range(len(position)):
            near = {}
            for p in position[a:]:
                if p - position[a] < window:
                    near.setdefault(word[p], p)
            if set(near) != wanted:
                continue
            q = sorted(near.values())
            if (not strict or allowed(q, tokens, side)) and (best is None or len(q) > len(best)):
                best = q
    return best


def named_corrected(names, wanted, address, assigned, city):
    """is one of the wanted institutions named, apart from the names of the institutions assigned to the address?"""
    if set(wanted) & set(assigned):
        return True
    tokens = split(address)
    own = [set(q) for i in assigned if (q := find(names, i, tokens, city.get(i), strict=False))]
    used = set().union(*own)
    rest = [t for z, t in enumerate(tokens) if z not in used]
    acronyms = capitals(address)
    assigned_acronyms = set().union(*[names.acronyms.get(i) or set() for i in assigned])
    for i in wanted:
        if find(names, i, rest, city.get(i)):
            return True
        q = find(names, i, tokens, city.get(i), side=True)
        if q and set(q) <= used:
            return True
        q = find(names, i, tokens, city.get(i))
        if q and any(o < set(q) for o in own):
            return True
        if names.acronyms.get(i) and (names.acronyms[i] - assigned_acronyms) & acronyms:
            return True
    return False
