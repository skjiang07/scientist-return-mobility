"""Does a printed address name a given institution? Rule of the computer program.

Names, alternative names and acronyms come from the OpenAlex institutions table. The rule was adjusted on addresses
from other years and fixed on 27 December 2026, before any return through another institution was read.

An address names an institution if at least 92% of the weight of the words of one of its names stand close together in
the address (rare words weigh more), or if its acronym is printed in capital letters. Names that consist of common
words only count if all words stand together and the city of the institution is printed too.
"""

import math
import re
import sys
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import SNAPSHOT, people

SHARE = 0.92  # share of the weight of a name that must be found
EXTRA = 1  # other words allowed between the words of a name
RARE = 3.5  # smallest weight of a word that makes a name distinctive

SPELLINGS = {  # one word in several languages and abbreviations
    "university": (
        "univ univs universidad universidade universitat universitaet universite universita universitas uniwersytet universitet "
        "universitetet universiteit universitesi universities yliopisto egyetem univerzita univerzitet univerza universitatea "
        "uni unv"
    ),
    "institute": "inst insts instituto institut istituto instytut instituut institutet institutes institutul institucion instituts",
    "national": "natl nacional nazionale nationale nationales nacionales nat nazionali nationaal narodowy",
    "academy": "acad academia academie akademie accademia akademia academies akad",
    "science": (
        "sci sciences scientific scientifique cientifica cientificas ciencias ciencia scienze wissenschaften wissenschaft nauk "
        "scientifiques scientifica"
    ),
    "technology": (
        "technol tech technological tecnologia tecnologico tecnologica technologie technologies technologique tecnologicas " "technologii"
    ),
    "technical": "technische tecnica technique technischen tekniska teknik tekniske",
    "polytechnic": "politecnico polytechnique politecnica polytech politechnika polytechnical politecnic",
    "hospital": "hosp hospitals hopital hopitaux ospedale ospedaliera ospedali krankenhaus klinikum hospitalier hospitalar hospitalario",
    "center": "ctr centre centro zentrum centrum cent centers centres centros",
    "laboratory": "lab labs laboratoire laboratorio laboratories laboratorios labor",
    "college": "coll colegio colleges",
    "school": "sch schl escuela escola ecole scuola schools",
    "medicine": "med medical medicina medizin medicinal medicines medizinische medica medicale medico",
    "research": "res recherche recherches investigacion investigaciones pesquisa pesquisas ricerca ricerche forschung investigacao",
    "engineering": "eng engn engg ingenieria engenharia ingenierie",
    "agriculture": "agr agric agricultural agronomique agropecuaria agricola agronomy agraria agrarias agrar",
    "physics": "phys fisica physik physique",
    "chemistry": "chem quimica chimie chemie",
    "biology": "biol biologia biologie biological",
    "mathematics": "math matematica mathematik mathematiques",
    "federal": "fed",
    "state": "estadual estatal stat",
    "catholic": "catolica cattolica catholique katholieke katolicki",
    "autonomous": "autonoma autonomo autonome",
    "foundation": "fdn fundacion fundacao fondazione fondation stiftung",
    "council": "consejo consiglio conseil",
    "health": "sante salud saude",
    "clinic": "clin clinical clinica clinico clinique",
    "vienna": "wien",
    "munich": "munchen muenchen",
    "cologne": "koln koeln",
    "zurich": "zuerich",
    "rome": "roma",
    "milan": "milano",
    "turin": "torino",
    "florence": "firenze",
    "naples": "napoli",
    "genoa": "genova",
    "padua": "padova",
    "lisbon": "lisboa",
    "geneva": "geneve",
    "warsaw": "warszawa warszawski",
    "moscow": "moskva",
    "seville": "sevilla",
    "gothenburg": "goteborg",
    "copenhagen": "kobenhavn",
    "athens": "athina",
    "brussels": "bruxelles brussel",
    "prague": "praha",
    "basel": "bale",
    "bern": "berne",
    "saint": "st sankt san santa santo ste",
    "new": "nova nuova",
    "technion": "technion",
}
SAME = {spelling: word for word, spellings in SPELLINGS.items() for spelling in spellings.split()}
IGNORED = set(
    "of the de di do da du des la le las los el del della delle degli dei dos das for and et y und fur fuer a an in at on "
    "to e i der die das dem den van von zu l d s am im für per il lo gli i al".split()
)
EAST_ASIAN = re.compile("[\u3040-\u30ff\u3400-\u9fff\uac00-\ud7af]")
LETTERS = {"ß": "ss", "ø": "o", "Ø": "O", "ł": "l", "Ł": "L", "đ": "d", "æ": "ae", "œ": "oe", "ı": "i"}


def plain(text):
    """letters without accents"""
    text = "".join(c for c in unicodedata.normalize("NFKD", text) if not unicodedata.combining(c))
    for letter, replacement in LETTERS.items():
        text = text.replace(letter, replacement)
    return text


def words(text):
    """words in lower case, one spelling per word, without articles and prepositions"""
    text = plain(text).lower().replace("&", " and ")
    text = re.sub(r"['’`´]", "", text)
    text = re.sub(r"\b([a-z])\.(?=[a-z]\b)", r"\1", text)
    found = re.findall(r"[a-z0-9]+|[\u0370-\u1fff\u3040-\u9fff\uac00-\ud7af]+", text)
    return [w for w in (SAME.get(w, w) for w in found) if w not in IGNORED]


def capitals(text):
    """words with at least two capital letters, such as acronyms"""
    return set(re.findall(r"(?<![A-Za-z])[A-Z][A-Za-z]*[A-Z][A-Za-z]*(?![a-z])", plain(text).replace(".", "")))


class Names:
    """names of all institutions as sets of words, acronyms, and the weight of every word by country"""

    def __init__(self):
        files = [f for f in sorted((SNAPSHOT / "institutions").rglob("*.parquet")) if not f.name.startswith("._")]
        columns = ["id", "display_name", "display_name_acronyms", "display_name_alternatives", "country_code"]
        t = pd.concat([pq.read_table(f, columns=columns).to_pandas() for f in files])
        self.country, self.names, self.acronyms = {}, {}, {}
        used, self.number = defaultdict(Counter), Counter()
        for id, name, acronyms, others, country in t.itertuples(index=False, name=None):
            i = int(id.rsplit("/I", 1)[1])
            others = list(others) if others is not None else []
            acronyms = list(acronyms) if acronyms is not None else []
            self.country[i], self.names[i] = country, set()
            for v in [name, *others]:
                key = tuple(dict.fromkeys(words(re.sub(r"\s*\([^)]*\)\s*$", "", v or ""))))
                if key and not (len(key) == 1 and len(key[0]) < 4 and not EAST_ASIAN.search(key[0])):
                    self.names[i].add(key)
            self.acronyms[i] = {plain(a).replace(".", "").replace(" ", "") for a in acronyms if len(a) >= 3}
            self.acronyms[i] |= {plain(a) for a in others if a.isupper() and 3 <= len(a) <= 8 and a.isalpha()}
            used[country].update(set().union(*self.names[i]) if self.names[i] else set())
            self.number[country] += 1
        self.rarity = {c: {w: math.log((self.number[c] + 1) / (k + 0.5)) for w, k in q.items()} for c, q in used.items()}

    def weights(self, i, name):
        country = self.country[i]
        unknown = math.log(self.number[country] + 1)
        return [max(self.rarity.get(country, {}).get(w, unknown), 0.05) for w in name]


def match(names, i, name, printed, city):
    """words of the name that are found in the address (a set), whether the name consists of common words, or None"""
    weight = names.weights(i, name)
    found = [w in printed for w in name]
    common = max(weight) < RARE
    if common:
        if not all(found) or not city or not set(city) <= printed:
            return None
    else:
        hit = [w for w, f in zip(weight, found) if f]
        if sum(hit) < SHARE * sum(weight) or max(hit) < RARE:
            return None
    return {w for w, f in zip(name, found) if f}, common


def named(names, i, address, city=None):
    """is institution i named in the address? city: words of its city"""
    tokens = words(address)
    printed = set(tokens)
    for name in names.names.get(i, ()):
        m = match(names, i, name, printed, city)
        if m is None:
            continue
        wanted, common = m
        window = len(wanted) + (0 if common else EXTRA)
        position = [p for p, w in enumerate(tokens) if w in wanted]
        for a in range(len(position)):
            near = {tokens[p] for p in position[a:] if p - position[a] < window}
            if near == wanted:
                return True
    return bool(names.acronyms.get(i) and names.acronyms[i] & capitals(address))


class Program:
    """answers for institutions and for groups of organisations"""

    def __init__(self):
        self.names = Names()
        e = pd.read_parquet(people("institutions"), columns=["i", "family", "city", "rprimary"])
        self.family = dict(zip(e.i, e.family))
        self.members = e.groupby("family").i.agg(list).to_dict()
        self.city = {i: words(c) if isinstance(c, str) else [] for i, c in zip(e.i, e.city)}
        self.region = dict(zip(e.i, e.rprimary))
        self.known = {}

    def one(self, i, address):
        if (i, address) not in self.known:
            self.known[i, address] = named(self.names, i, address, self.city.get(i))
        return self.known[i, address]

    def any(self, ids, addresses):
        return any(self.one(i, a) for a in addresses for i in ids)

    def group(self, ids):
        """the institutions and all members of their groups"""
        return sorted({m for i in ids for m in self.members.get(self.family.get(i), [i])})
