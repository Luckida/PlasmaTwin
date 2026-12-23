# Зарегистрированные химические данные

Это все декларативные записи банка, включая альтернативы и оценки. Рабочая сеть конкретного запуска зависит от состава, флагов, доступных состояний и политики коэффициентов. Это не список всех возможных реакций природы.

Всего зарегистрировано **142 записей** в 5 группах. Источники и Q/области — в полных записях и CSV; таблица не назначает отсутствующие коэффициенты.

## H

Записей: 10. Выбор по умолчанию: `{}`. Участники-селекторы раскрыты в `selectors` этого JSON.

| ID и строка JSON | Реагенты → продукты | Тип | Коэффициенты | Статус / набор |
|---|---|---|---|---|
| `UMIST22:74` (локально, `data/reactions/H/reactions.json#L6`) | H- + H → H2 + e | `heavy_chemistry` | k(T), строка 2 (локально, `data/reactions/H/rate_coefficients.csv#L2`) | запись банка |
| `UMIST22:500` (локально, `data/reactions/H/reactions.json#L22`) | H + H2+ → H2 + H+ | `charge_exchange` | k(T), строка 4 (локально, `data/reactions/H/rate_coefficients.csv#L4`) | запись банка |
| `UMIST22:1524` (локально, `data/reactions/H/reactions.json#L38`) | H2+ + e → 2 H | `dissociative_recombination` | k(T), строка 5 (локально, `data/reactions/H/rate_coefficients.csv#L5`) | запись банка |
| `UMIST22:1577` (локально, `data/reactions/H/reactions.json#L53`) | H3+ + e → H2 + H | `dissociative_recombination` | k(T), строка 6 (локально, `data/reactions/H/rate_coefficients.csv#L6`) | запись банка |
| `UMIST22:1578` (локально, `data/reactions/H/reactions.json#L69`) | H3+ + e → 3 H | `dissociative_recombination` | k(T), строка 7 (локально, `data/reactions/H/rate_coefficients.csv#L7`) | запись банка |
| `UMIST22:3196` (локально, `data/reactions/H/reactions.json#L84`) | H2+ + H2 → H3+ + H | `heavy_chemistry` | k(T), строка 8 (локально, `data/reactions/H/rate_coefficients.csv#L8`) | запись банка |
| `UMIST22:6353` (локально, `data/reactions/H/reactions.json#L100`) | H- + H+ → 2 H | `mutual_neutralization` | k(T), строка 9 (локально, `data/reactions/H/rate_coefficients.csv#L9`) | запись банка |
| `UMIST22:6354` (локально, `data/reactions/H/reactions.json#L115`) | H- + H2+ → H2 + H | `mutual_neutralization` | k(T), строка 10 (локально, `data/reactions/H/rate_coefficients.csv#L10`) | запись банка |
| `UMIST22:6357` (локально, `data/reactions/H/reactions.json#L131`) | H- + H3+ → 2 H + H2 | `mutual_neutralization` | k(T), строка 11 (локально, `data/reactions/H/rate_coefficients.csv#L11`) | запись банка |
| `LS05:Hplus_H:CX` (локально, `data/reactions/H/reactions.json#L147`) | H+ + H → H + H+ | `charge_exchange` | σ(E), строка 2 (локально, `data/reactions/H/cross_sections.csv#L2`) | запись банка |

## H--He

Записей: 18. Выбор по умолчанию: `{"He_H_chemiionization": "RD82", "HeH_recombination": "UMIST22", "HeH_H_exchange": "UMIST22"}`. Участники-селекторы раскрыты в `selectors` этого JSON.

| ID и строка JSON | Реагенты → продукты | Тип | Коэффициенты | Статус / набор |
|---|---|---|---|---|
| `UMIST22:469` (локально, `data/reactions/H--He/reactions.json#L6`) | H2 + He+ → He + H2+ | `charge_exchange` | k(T), строка 2 (локально, `data/reactions/H--He/rate_coefficients.csv#L2`) | запись банка |
| `UMIST22:1711` (локально, `data/reactions/H--He/reactions.json#L22`) | HeH+ + e → He + H | `dissociative_recombination` | k(T), строка 3 (локально, `data/reactions/H--He/rate_coefficients.csv#L3`) | запись банка; UMIST22 |
| `UMIST22:3272` (локально, `data/reactions/H--He/reactions.json#L40`) | H2 + He+ → H+ + H + He | `heavy_chemistry` | k(T), строка 4 (локально, `data/reactions/H--He/rate_coefficients.csv#L4`) | запись банка |
| `UMIST22:3273` (локально, `data/reactions/H--He/reactions.json#L57`) | H2 + HeH+ → He + H3+ | `heavy_chemistry` | k(T), строка 5 (локально, `data/reactions/H--He/rate_coefficients.csv#L5`) | запись банка |
| `UMIST22:3682` (локально, `data/reactions/H--He/reactions.json#L73`) | H + HeH+ → He + H2+ | `heavy_chemistry` | k(T), строка 6 (локально, `data/reactions/H--He/rate_coefficients.csv#L6`) | запись банка; UMIST22 |
| `UMIST22:6364` (локально, `data/reactions/H--He/reactions.json#L91`) | H- + He+ → H + He | `mutual_neutralization` | k(T), строка 7 (локально, `data/reactions/H--He/rate_coefficients.csv#L7`) | запись банка |
| `RD82:He3S_H:PI` (локально, `data/reactions/H--He/reactions.json#L107`) | He(2^3S) + H → He + H+ + e | `penning` | k(T), строка 8 (локально, `data/reactions/H--He/rate_coefficients.csv#L8`) | запись банка; RD82 |
| `RD82:He3S_H:AI` (локально, `data/reactions/H--He/reactions.json#L126`) | He(2^3S) + H → HeH+ + e | `associative_ionization` | k(T), строка 9 (локально, `data/reactions/H--He/rate_coefficients.csv#L9`) | запись банка; RD82 |
| `GM25:He3S_H:PI` (локально, `data/reactions/H--He/reactions.json#L144`) | He(2^3S) + H → He + H+ + e | `penning` | k(T), строка 10 (локально, `data/reactions/H--He/rate_coefficients.csv#L10`) | запись банка; GM25 |
| `GM25:He3S_H:AI` (локально, `data/reactions/H--He/reactions.json#L163`) | He(2^3S) + H → HeH+ + e | `associative_ionization` | k(T), строка 14 (локально, `data/reactions/H--He/rate_coefficients.csv#L14`) | запись банка; GM25 |
| `GM25:He1S_H:PI` (локально, `data/reactions/H--He/reactions.json#L181`) | He(2^1S) + H → He + H+ + e | `penning` | k(T), строка 18 (локально, `data/reactions/H--He/rate_coefficients.csv#L18`) | запись банка; GM25 |
| `GM25:He1S_H:AI` (локально, `data/reactions/H--He/reactions.json#L200`) | He(2^1S) + H → HeH+ + e | `associative_ionization` | k(T), строка 22 (локально, `data/reactions/H--He/rate_coefficients.csv#L22`) | запись банка; GM25 |
| `GM25:He3S_Hplus:CT` (локально, `data/reactions/H--He/reactions.json#L218`) | He(2^3S) + H+ → He+ + H | `charge_exchange` | k(T), строка 26 (локально, `data/reactions/H--He/rate_coefficients.csv#L26`) | оценка, по умолчанию выключена |
| `GM25:He1S_Hplus:CT` (локально, `data/reactions/H--He/reactions.json#L235`) | He(2^1S) + H+ → He+ + H | `charge_exchange` | k(T), строка 30 (локально, `data/reactions/H--He/rate_coefficients.csv#L30`) | оценка, по умолчанию выключена |
| `GM25:Heplus_H:RCT` (локально, `data/reactions/H--He/reactions.json#L252`) | He+ + H → He + H+ | `charge_exchange` | k(T), строка 34 (локально, `data/reactions/H--He/rate_coefficients.csv#L34`) | запись банка; с фотоном |
| `GM25:HeH_e:DR` (локально, `data/reactions/H--He/reactions.json#L269`) | HeH+ + e → He + H | `dissociative_recombination` | k(T), строка 38 (локально, `data/reactions/H--He/rate_coefficients.csv#L38`) | запись банка; GM25 |
| `GM25:HeH_H:exchange` (локально, `data/reactions/H--He/reactions.json#L287`) | HeH+ + H → He + H2+ | `heavy_chemistry` | k(T), строка 42 (локально, `data/reactions/H--He/rate_coefficients.csv#L42`) | запись банка; GM25 |
| `GM25:H2plus_He:exchange` (локально, `data/reactions/H--He/reactions.json#L305`) | H2+ + He → HeH+ + H | `heavy_chemistry` | k(T), строка 46 (локально, `data/reactions/H--He/rate_coefficients.csv#L46`) | запись банка |

## H--Li

Записей: 79. Выбор по умолчанию: `{}`. Участники-селекторы раскрыты в `selectors` этого JSON.

| ID и строка JSON | Реагенты → продукты | Тип | Коэффициенты | Статус / набор |
|---|---|---|---|---|
| `GP98:Li_Hplus:CT` (локально, `data/reactions/H--Li/reactions.json#L10`) | Li + H+ → Li+ + H | `charge_exchange` | k(T), строка 2 (локально, `data/reactions/H--Li/rate_coefficients.csv#L2`) | запись банка |
| `GP98:Li_Hplus:RCT` (локально, `data/reactions/H--Li/reactions.json#L27`) | Li + H+ → Li+ + H | `charge_exchange` | k(T), строка 3 (локально, `data/reactions/H--Li/rate_coefficients.csv#L3`) | запись банка; с фотоном |
| `GP98:H_Liplus:inverse_CT` (локально, `data/reactions/H--Li/reactions.json#L44`) | Li+ + H → Li + H+ | `charge_exchange` | k(T), строка 2 (локально, `data/reactions/H--Li/rate_coefficients.csv#L2`) | запись банка |
| `BBA03:2s->2p` (локально, `data/reactions/H--Li/reactions.json#L61`) | H + 2s → H + 2p | `heavy_quenching` | k(T), строка 4 (локально, `data/reactions/H--Li/rate_coefficients.csv#L4`) | запись банка; BBA03 |
| `BBA03:2s->3s` (локально, `data/reactions/H--Li/reactions.json#L79`) | H + 2s → H + 3s | `heavy_quenching` | k(T), строка 5 (локально, `data/reactions/H--Li/rate_coefficients.csv#L5`) | запись банка; BBA03 |
| `BBA03:2s->3p` (локально, `data/reactions/H--Li/reactions.json#L97`) | H + 2s → H + 3p | `heavy_quenching` | k(T), строка 6 (локально, `data/reactions/H--Li/rate_coefficients.csv#L6`) | запись банка; BBA03 |
| `BBA03:2s->3d` (локально, `data/reactions/H--Li/reactions.json#L115`) | H + 2s → H + 3d | `heavy_quenching` | k(T), строка 7 (локально, `data/reactions/H--Li/rate_coefficients.csv#L7`) | запись банка; BBA03 |
| `BBA03:2s->4s` (локально, `data/reactions/H--Li/reactions.json#L133`) | H + 2s → H + 4s | `heavy_quenching` | k(T), строка 8 (локально, `data/reactions/H--Li/rate_coefficients.csv#L8`) | запись банка; BBA03 |
| `BBA03:2s->4p` (локально, `data/reactions/H--Li/reactions.json#L151`) | H + 2s → H + 4p | `heavy_quenching` | k(T), строка 9 (локально, `data/reactions/H--Li/rate_coefficients.csv#L9`) | запись банка; BBA03 |
| `BBA03:2s->4d` (локально, `data/reactions/H--Li/reactions.json#L169`) | H + 2s → H + 4d | `heavy_quenching` | k(T), строка 10 (локально, `data/reactions/H--Li/rate_coefficients.csv#L10`) | запись банка; BBA03 |
| `BBA03:2s->4f` (локально, `data/reactions/H--Li/reactions.json#L187`) | H + 2s → H + 4f | `heavy_quenching` | k(T), строка 11 (локально, `data/reactions/H--Li/rate_coefficients.csv#L11`) | запись банка; BBA03 |
| `BBA03:2s->H-+Li+` (локально, `data/reactions/H--Li/reactions.json#L205`) | H + 2s → H- + Li+ | `charge_exchange` | k(T), строка 12 (локально, `data/reactions/H--Li/rate_coefficients.csv#L12`) | запись банка; BBA03 |
| `BBA03:2p->2s` (локально, `data/reactions/H--Li/reactions.json#L223`) | H + 2p → H + 2s | `heavy_quenching` | k(T), строка 13 (локально, `data/reactions/H--Li/rate_coefficients.csv#L13`) | запись банка; BBA03 |
| `BBA03:2p->3s` (локально, `data/reactions/H--Li/reactions.json#L241`) | H + 2p → H + 3s | `heavy_quenching` | k(T), строка 14 (локально, `data/reactions/H--Li/rate_coefficients.csv#L14`) | запись банка; BBA03 |
| `BBA03:2p->3p` (локально, `data/reactions/H--Li/reactions.json#L259`) | H + 2p → H + 3p | `heavy_quenching` | k(T), строка 15 (локально, `data/reactions/H--Li/rate_coefficients.csv#L15`) | запись банка; BBA03 |
| `BBA03:2p->3d` (локально, `data/reactions/H--Li/reactions.json#L277`) | H + 2p → H + 3d | `heavy_quenching` | k(T), строка 16 (локально, `data/reactions/H--Li/rate_coefficients.csv#L16`) | запись банка; BBA03 |
| `BBA03:2p->4s` (локально, `data/reactions/H--Li/reactions.json#L295`) | H + 2p → H + 4s | `heavy_quenching` | k(T), строка 17 (локально, `data/reactions/H--Li/rate_coefficients.csv#L17`) | запись банка; BBA03 |
| `BBA03:2p->4p` (локально, `data/reactions/H--Li/reactions.json#L313`) | H + 2p → H + 4p | `heavy_quenching` | k(T), строка 18 (локально, `data/reactions/H--Li/rate_coefficients.csv#L18`) | запись банка; BBA03 |
| `BBA03:2p->4d` (локально, `data/reactions/H--Li/reactions.json#L331`) | H + 2p → H + 4d | `heavy_quenching` | k(T), строка 19 (локально, `data/reactions/H--Li/rate_coefficients.csv#L19`) | запись банка; BBA03 |
| `BBA03:2p->4f` (локально, `data/reactions/H--Li/reactions.json#L349`) | H + 2p → H + 4f | `heavy_quenching` | k(T), строка 20 (локально, `data/reactions/H--Li/rate_coefficients.csv#L20`) | запись банка; BBA03 |
| `BBA03:2p->H-+Li+` (локально, `data/reactions/H--Li/reactions.json#L367`) | H + 2p → H- + Li+ | `charge_exchange` | k(T), строка 21 (локально, `data/reactions/H--Li/rate_coefficients.csv#L21`) | запись банка; BBA03 |
| `BBA03:3s->2s` (локально, `data/reactions/H--Li/reactions.json#L385`) | H + 3s → H + 2s | `heavy_quenching` | k(T), строка 22 (локально, `data/reactions/H--Li/rate_coefficients.csv#L22`) | запись банка; BBA03 |
| `BBA03:3s->2p` (локально, `data/reactions/H--Li/reactions.json#L403`) | H + 3s → H + 2p | `heavy_quenching` | k(T), строка 23 (локально, `data/reactions/H--Li/rate_coefficients.csv#L23`) | запись банка; BBA03 |
| `BBA03:3s->3p` (локально, `data/reactions/H--Li/reactions.json#L421`) | H + 3s → H + 3p | `heavy_quenching` | k(T), строка 24 (локально, `data/reactions/H--Li/rate_coefficients.csv#L24`) | запись банка; BBA03 |
| `BBA03:3s->3d` (локально, `data/reactions/H--Li/reactions.json#L439`) | H + 3s → H + 3d | `heavy_quenching` | k(T), строка 25 (локально, `data/reactions/H--Li/rate_coefficients.csv#L25`) | запись банка; BBA03 |
| `BBA03:3s->4s` (локально, `data/reactions/H--Li/reactions.json#L457`) | H + 3s → H + 4s | `heavy_quenching` | k(T), строка 26 (локально, `data/reactions/H--Li/rate_coefficients.csv#L26`) | запись банка; BBA03 |
| `BBA03:3s->4p` (локально, `data/reactions/H--Li/reactions.json#L475`) | H + 3s → H + 4p | `heavy_quenching` | k(T), строка 27 (локально, `data/reactions/H--Li/rate_coefficients.csv#L27`) | запись банка; BBA03 |
| `BBA03:3s->4d` (локально, `data/reactions/H--Li/reactions.json#L493`) | H + 3s → H + 4d | `heavy_quenching` | k(T), строка 28 (локально, `data/reactions/H--Li/rate_coefficients.csv#L28`) | запись банка; BBA03 |
| `BBA03:3s->4f` (локально, `data/reactions/H--Li/reactions.json#L511`) | H + 3s → H + 4f | `heavy_quenching` | k(T), строка 29 (локально, `data/reactions/H--Li/rate_coefficients.csv#L29`) | запись банка; BBA03 |
| `BBA03:3s->H-+Li+` (локально, `data/reactions/H--Li/reactions.json#L529`) | H + 3s → H- + Li+ | `charge_exchange` | k(T), строка 30 (локально, `data/reactions/H--Li/rate_coefficients.csv#L30`) | запись банка; BBA03 |
| `BBA03:3p->2s` (локально, `data/reactions/H--Li/reactions.json#L547`) | H + 3p → H + 2s | `heavy_quenching` | k(T), строка 31 (локально, `data/reactions/H--Li/rate_coefficients.csv#L31`) | запись банка; BBA03 |
| `BBA03:3p->2p` (локально, `data/reactions/H--Li/reactions.json#L565`) | H + 3p → H + 2p | `heavy_quenching` | k(T), строка 32 (локально, `data/reactions/H--Li/rate_coefficients.csv#L32`) | запись банка; BBA03 |
| `BBA03:3p->3s` (локально, `data/reactions/H--Li/reactions.json#L583`) | H + 3p → H + 3s | `heavy_quenching` | k(T), строка 33 (локально, `data/reactions/H--Li/rate_coefficients.csv#L33`) | запись банка; BBA03 |
| `BBA03:3p->3d` (локально, `data/reactions/H--Li/reactions.json#L601`) | H + 3p → H + 3d | `heavy_quenching` | k(T), строка 34 (локально, `data/reactions/H--Li/rate_coefficients.csv#L34`) | запись банка; BBA03 |
| `BBA03:3p->4s` (локально, `data/reactions/H--Li/reactions.json#L619`) | H + 3p → H + 4s | `heavy_quenching` | k(T), строка 35 (локально, `data/reactions/H--Li/rate_coefficients.csv#L35`) | запись банка; BBA03 |
| `BBA03:3p->4p` (локально, `data/reactions/H--Li/reactions.json#L637`) | H + 3p → H + 4p | `heavy_quenching` | k(T), строка 36 (локально, `data/reactions/H--Li/rate_coefficients.csv#L36`) | запись банка; BBA03 |
| `BBA03:3p->4d` (локально, `data/reactions/H--Li/reactions.json#L655`) | H + 3p → H + 4d | `heavy_quenching` | k(T), строка 37 (локально, `data/reactions/H--Li/rate_coefficients.csv#L37`) | запись банка; BBA03 |
| `BBA03:3p->4f` (локально, `data/reactions/H--Li/reactions.json#L673`) | H + 3p → H + 4f | `heavy_quenching` | k(T), строка 38 (локально, `data/reactions/H--Li/rate_coefficients.csv#L38`) | запись банка; BBA03 |
| `BBA03:3p->H-+Li+` (локально, `data/reactions/H--Li/reactions.json#L691`) | H + 3p → H- + Li+ | `charge_exchange` | k(T), строка 39 (локально, `data/reactions/H--Li/rate_coefficients.csv#L39`) | запись банка; BBA03 |
| `BBA03:3d->2s` (локально, `data/reactions/H--Li/reactions.json#L709`) | H + 3d → H + 2s | `heavy_quenching` | k(T), строка 40 (локально, `data/reactions/H--Li/rate_coefficients.csv#L40`) | запись банка; BBA03 |
| `BBA03:3d->2p` (локально, `data/reactions/H--Li/reactions.json#L727`) | H + 3d → H + 2p | `heavy_quenching` | k(T), строка 41 (локально, `data/reactions/H--Li/rate_coefficients.csv#L41`) | запись банка; BBA03 |
| `BBA03:3d->3s` (локально, `data/reactions/H--Li/reactions.json#L745`) | H + 3d → H + 3s | `heavy_quenching` | k(T), строка 42 (локально, `data/reactions/H--Li/rate_coefficients.csv#L42`) | запись банка; BBA03 |
| `BBA03:3d->3p` (локально, `data/reactions/H--Li/reactions.json#L763`) | H + 3d → H + 3p | `heavy_quenching` | k(T), строка 43 (локально, `data/reactions/H--Li/rate_coefficients.csv#L43`) | запись банка; BBA03 |
| `BBA03:3d->4s` (локально, `data/reactions/H--Li/reactions.json#L781`) | H + 3d → H + 4s | `heavy_quenching` | k(T), строка 44 (локально, `data/reactions/H--Li/rate_coefficients.csv#L44`) | запись банка; BBA03 |
| `BBA03:3d->4p` (локально, `data/reactions/H--Li/reactions.json#L799`) | H + 3d → H + 4p | `heavy_quenching` | k(T), строка 45 (локально, `data/reactions/H--Li/rate_coefficients.csv#L45`) | запись банка; BBA03 |
| `BBA03:3d->4d` (локально, `data/reactions/H--Li/reactions.json#L817`) | H + 3d → H + 4d | `heavy_quenching` | k(T), строка 46 (локально, `data/reactions/H--Li/rate_coefficients.csv#L46`) | запись банка; BBA03 |
| `BBA03:3d->4f` (локально, `data/reactions/H--Li/reactions.json#L835`) | H + 3d → H + 4f | `heavy_quenching` | k(T), строка 47 (локально, `data/reactions/H--Li/rate_coefficients.csv#L47`) | запись банка; BBA03 |
| `BBA03:3d->H-+Li+` (локально, `data/reactions/H--Li/reactions.json#L853`) | H + 3d → H- + Li+ | `charge_exchange` | k(T), строка 48 (локально, `data/reactions/H--Li/rate_coefficients.csv#L48`) | запись банка; BBA03 |
| `BBA03:4s->2s` (локально, `data/reactions/H--Li/reactions.json#L871`) | H + 4s → H + 2s | `heavy_quenching` | k(T), строка 49 (локально, `data/reactions/H--Li/rate_coefficients.csv#L49`) | запись банка; BBA03 |
| `BBA03:4s->2p` (локально, `data/reactions/H--Li/reactions.json#L889`) | H + 4s → H + 2p | `heavy_quenching` | k(T), строка 50 (локально, `data/reactions/H--Li/rate_coefficients.csv#L50`) | запись банка; BBA03 |
| `BBA03:4s->3s` (локально, `data/reactions/H--Li/reactions.json#L907`) | H + 4s → H + 3s | `heavy_quenching` | k(T), строка 51 (локально, `data/reactions/H--Li/rate_coefficients.csv#L51`) | запись банка; BBA03 |
| `BBA03:4s->3p` (локально, `data/reactions/H--Li/reactions.json#L925`) | H + 4s → H + 3p | `heavy_quenching` | k(T), строка 52 (локально, `data/reactions/H--Li/rate_coefficients.csv#L52`) | запись банка; BBA03 |
| `BBA03:4s->3d` (локально, `data/reactions/H--Li/reactions.json#L943`) | H + 4s → H + 3d | `heavy_quenching` | k(T), строка 53 (локально, `data/reactions/H--Li/rate_coefficients.csv#L53`) | запись банка; BBA03 |
| `BBA03:4s->H-+Li+` (локально, `data/reactions/H--Li/reactions.json#L961`) | H + 4s → H- + Li+ | `charge_exchange` | k(T), строка 54 (локально, `data/reactions/H--Li/rate_coefficients.csv#L54`) | запись банка; BBA03 |
| `BBA03:4p->2s` (локально, `data/reactions/H--Li/reactions.json#L979`) | H + 4p → H + 2s | `heavy_quenching` | k(T), строка 55 (локально, `data/reactions/H--Li/rate_coefficients.csv#L55`) | запись банка; BBA03 |
| `BBA03:4p->2p` (локально, `data/reactions/H--Li/reactions.json#L997`) | H + 4p → H + 2p | `heavy_quenching` | k(T), строка 56 (локально, `data/reactions/H--Li/rate_coefficients.csv#L56`) | запись банка; BBA03 |
| `BBA03:4p->3s` (локально, `data/reactions/H--Li/reactions.json#L1015`) | H + 4p → H + 3s | `heavy_quenching` | k(T), строка 57 (локально, `data/reactions/H--Li/rate_coefficients.csv#L57`) | запись банка; BBA03 |
| `BBA03:4p->3p` (локально, `data/reactions/H--Li/reactions.json#L1033`) | H + 4p → H + 3p | `heavy_quenching` | k(T), строка 58 (локально, `data/reactions/H--Li/rate_coefficients.csv#L58`) | запись банка; BBA03 |
| `BBA03:4p->3d` (локально, `data/reactions/H--Li/reactions.json#L1051`) | H + 4p → H + 3d | `heavy_quenching` | k(T), строка 59 (локально, `data/reactions/H--Li/rate_coefficients.csv#L59`) | запись банка; BBA03 |
| `BBA03:4p->H-+Li+` (локально, `data/reactions/H--Li/reactions.json#L1069`) | H + 4p → H- + Li+ | `charge_exchange` | k(T), строка 60 (локально, `data/reactions/H--Li/rate_coefficients.csv#L60`) | запись банка; BBA03 |
| `BBA03:4d->2s` (локально, `data/reactions/H--Li/reactions.json#L1087`) | H + 4d → H + 2s | `heavy_quenching` | k(T), строка 61 (локально, `data/reactions/H--Li/rate_coefficients.csv#L61`) | запись банка; BBA03 |
| `BBA03:4d->2p` (локально, `data/reactions/H--Li/reactions.json#L1105`) | H + 4d → H + 2p | `heavy_quenching` | k(T), строка 62 (локально, `data/reactions/H--Li/rate_coefficients.csv#L62`) | запись банка; BBA03 |
| `BBA03:4d->3s` (локально, `data/reactions/H--Li/reactions.json#L1123`) | H + 4d → H + 3s | `heavy_quenching` | k(T), строка 63 (локально, `data/reactions/H--Li/rate_coefficients.csv#L63`) | запись банка; BBA03 |
| `BBA03:4d->3p` (локально, `data/reactions/H--Li/reactions.json#L1141`) | H + 4d → H + 3p | `heavy_quenching` | k(T), строка 64 (локально, `data/reactions/H--Li/rate_coefficients.csv#L64`) | запись банка; BBA03 |
| `BBA03:4d->3d` (локально, `data/reactions/H--Li/reactions.json#L1159`) | H + 4d → H + 3d | `heavy_quenching` | k(T), строка 65 (локально, `data/reactions/H--Li/rate_coefficients.csv#L65`) | запись банка; BBA03 |
| `BBA03:4f->2s` (локально, `data/reactions/H--Li/reactions.json#L1177`) | H + 4f → H + 2s | `heavy_quenching` | k(T), строка 66 (локально, `data/reactions/H--Li/rate_coefficients.csv#L66`) | запись банка; BBA03 |
| `BBA03:4f->2p` (локально, `data/reactions/H--Li/reactions.json#L1195`) | H + 4f → H + 2p | `heavy_quenching` | k(T), строка 67 (локально, `data/reactions/H--Li/rate_coefficients.csv#L67`) | запись банка; BBA03 |
| `BBA03:4f->3s` (локально, `data/reactions/H--Li/reactions.json#L1213`) | H + 4f → H + 3s | `heavy_quenching` | k(T), строка 68 (локально, `data/reactions/H--Li/rate_coefficients.csv#L68`) | запись банка; BBA03 |
| `BBA03:4f->3p` (локально, `data/reactions/H--Li/reactions.json#L1231`) | H + 4f → H + 3p | `heavy_quenching` | k(T), строка 69 (локально, `data/reactions/H--Li/rate_coefficients.csv#L69`) | запись банка; BBA03 |
| `BBA03:4f->3d` (локально, `data/reactions/H--Li/reactions.json#L1249`) | H + 4f → H + 3d | `heavy_quenching` | k(T), строка 70 (локально, `data/reactions/H--Li/rate_coefficients.csv#L70`) | запись банка; BBA03 |
| `BBA03:H-+Li+->2s` (локально, `data/reactions/H--Li/reactions.json#L1267`) | H- + Li+ → H + 2s | `mutual_neutralization` | k(T), строка 71 (локально, `data/reactions/H--Li/rate_coefficients.csv#L71`) | запись банка; BBA03 |
| `BBA03:H-+Li+->2p` (локально, `data/reactions/H--Li/reactions.json#L1285`) | H- + Li+ → H + 2p | `mutual_neutralization` | k(T), строка 72 (локально, `data/reactions/H--Li/rate_coefficients.csv#L72`) | запись банка; BBA03 |
| `BBA03:H-+Li+->3s` (локально, `data/reactions/H--Li/reactions.json#L1303`) | H- + Li+ → H + 3s | `mutual_neutralization` | k(T), строка 73 (локально, `data/reactions/H--Li/rate_coefficients.csv#L73`) | запись банка; BBA03 |
| `BBA03:H-+Li+->3p` (локально, `data/reactions/H--Li/reactions.json#L1321`) | H- + Li+ → H + 3p | `mutual_neutralization` | k(T), строка 74 (локально, `data/reactions/H--Li/rate_coefficients.csv#L74`) | запись банка; BBA03 |
| `BBA03:H-+Li+->3d` (локально, `data/reactions/H--Li/reactions.json#L1339`) | H- + Li+ → H + 3d | `mutual_neutralization` | k(T), строка 75 (локально, `data/reactions/H--Li/rate_coefficients.csv#L75`) | запись банка; BBA03 |
| `BBA03:H-+Li+->4s` (локально, `data/reactions/H--Li/reactions.json#L1357`) | H- + Li+ → H + 4s | `mutual_neutralization` | k(T), строка 76 (локально, `data/reactions/H--Li/rate_coefficients.csv#L76`) | запись банка; BBA03 |
| `BBA03:H-+Li+->4p` (локально, `data/reactions/H--Li/reactions.json#L1375`) | H- + Li+ → H + 4p | `mutual_neutralization` | k(T), строка 77 (локально, `data/reactions/H--Li/rate_coefficients.csv#L77`) | запись банка; BBA03 |
| `SW99:Hplus_Li:2p->3s` (локально, `data/reactions/H--Li/reactions.json#L1393`) | H+ + 2p → H+ + 3s | `heavy_quenching` | σ(E), строка 2 (локально, `data/reactions/H--Li/cross_sections.csv#L2`) | запись банка; SW99 |
| `SW99:Hplus_Li:3s->2p` (локально, `data/reactions/H--Li/reactions.json#L1411`) | H+ + 3s → H+ + 2p | `heavy_quenching` | σ(E), строка 502 (локально, `data/reactions/H--Li/cross_sections.csv#L502`) | запись банка; SW99 |

## He

Записей: 4. Выбор по умолчанию: `{}`. Участники-селекторы раскрыты в `selectors` этого JSON.

| ID и строка JSON | Реагенты → продукты | Тип | Коэффициенты | Статус / набор |
|---|---|---|---|---|
| `HE25:15:PI` (локально, `data/reactions/He/reactions.json#L18`) | 2 He(2^3S) → He + He+ + e | `penning` | k(T), строка 2 (локально, `data/reactions/He/rate_coefficients.csv#L2`) | запись банка |
| `HE25:14:AI` (локально, `data/reactions/He/reactions.json#L34`) | 2 He(2^3S) → He2+ + e | `associative_ionization` | k(T), строка 3 (локально, `data/reactions/He/rate_coefficients.csv#L3`) | запись банка |
| `HE25:9:DR_ground` (локально, `data/reactions/He/reactions.json#L49`) | He2+ + e → 2 He | `dissociative_recombination` | k(T), строка 4 (локально, `data/reactions/He/rate_coefficients.csv#L4`) | запись банка |
| `HE25:10:DR_triplet` (локально, `data/reactions/He/reactions.json#L64`) | He2+ + e → He(2^3S) + He | `dissociative_recombination` | k(T), строка 5 (локально, `data/reactions/He/rate_coefficients.csv#L5`) | запись банка |

## He--Li

Записей: 31. Выбор по умолчанию: `{"He_Li_penning": "Sixt2023"}`. Участники-селекторы раскрыты в `selectors` этого JSON.

| ID и строка JSON | Реагенты → продукты | Тип | Коэффициенты | Статус / набор |
|---|---|---|---|---|
| `BR15:2->3` (локально, `data/reactions/He--Li/reactions.json#L54`) | Li(2s) + He+ → Li+ + He(2^3S) | `charge_exchange` | σ(E), строка 2 (локально, `data/reactions/He--Li/cross_sections.csv#L2`); k(T), строка 2 (локально, `data/reactions/He--Li/rate_coefficients.csv#L2`) | запись банка |
| `BR15:3->2` (локально, `data/reactions/He--Li/reactions.json#L71`) | Li+ + He(2^3S) → Li(2s) + He+ | `charge_exchange` | σ(E), строка 312 (локально, `data/reactions/He--Li/cross_sections.csv#L312`); k(T), строка 407 (локально, `data/reactions/He--Li/rate_coefficients.csv#L407`) | запись банка |
| `BR15:2->4` (локально, `data/reactions/He--Li/reactions.json#L88`) | Li(2s) + He+ → Li+ + He(2^1S) | `charge_exchange` | σ(E), строка 621 (локально, `data/reactions/He--Li/cross_sections.csv#L621`); k(T), строка 83 (локально, `data/reactions/He--Li/rate_coefficients.csv#L83`) | запись банка |
| `BR15:4->2` (локально, `data/reactions/He--Li/reactions.json#L105`) | Li+ + He(2^1S) → Li(2s) + He+ | `charge_exchange` | σ(E), строка 1594 (локально, `data/reactions/He--Li/cross_sections.csv#L1594`); k(T), строка 650 (локально, `data/reactions/He--Li/rate_coefficients.csv#L650`) | запись банка |
| `BR15:2->5` (локально, `data/reactions/He--Li/reactions.json#L122`) | Li(2s) + He+ → Li+ + He(2^3P) | `charge_exchange` | σ(E), строка 2566 (локально, `data/reactions/He--Li/cross_sections.csv#L2566`); k(T), строка 164 (локально, `data/reactions/He--Li/rate_coefficients.csv#L164`) | запись банка |
| `BR15:5->2` (локально, `data/reactions/He--Li/reactions.json#L139`) | Li+ + He(2^3P) → Li(2s) + He+ | `charge_exchange` | σ(E), строка 2892 (локально, `data/reactions/He--Li/cross_sections.csv#L2892`); k(T), строка 893 (локально, `data/reactions/He--Li/rate_coefficients.csv#L893`) | запись банка |
| `BR15:2->6` (локально, `data/reactions/He--Li/reactions.json#L156`) | Li(2s) + He+ → Li(2p) + He+ | `heavy_quenching` | σ(E), строка 3217 (локально, `data/reactions/He--Li/cross_sections.csv#L3217`); k(T), строка 245 (локально, `data/reactions/He--Li/rate_coefficients.csv#L245`) | запись банка |
| `BR15:6->2` (локально, `data/reactions/He--Li/reactions.json#L173`) | Li(2p) + He+ → Li(2s) + He+ | `heavy_quenching` | σ(E), строка 4463 (локально, `data/reactions/He--Li/cross_sections.csv#L4463`); k(T), строка 1136 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1136`) | запись банка |
| `BR15:2->7` (локально, `data/reactions/He--Li/reactions.json#L190`) | Li(2s) + He+ → Li+ + He(2^1P) | `charge_exchange` | σ(E), строка 5708 (локально, `data/reactions/He--Li/cross_sections.csv#L5708`); k(T), строка 326 (локально, `data/reactions/He--Li/rate_coefficients.csv#L326`) | запись банка |
| `BR15:7->2` (локально, `data/reactions/He--Li/reactions.json#L207`) | Li+ + He(2^1P) → Li(2s) + He+ | `charge_exchange` | σ(E), строка 6056 (локально, `data/reactions/He--Li/cross_sections.csv#L6056`); k(T), строка 1541 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1541`) | запись банка |
| `BR15:3->5` (локально, `data/reactions/He--Li/reactions.json#L224`) | Li+ + He(2^3S) → Li+ + He(2^3P) | `heavy_quenching` | σ(E), строка 6403 (локально, `data/reactions/He--Li/cross_sections.csv#L6403`); k(T), строка 488 (локально, `data/reactions/He--Li/rate_coefficients.csv#L488`) | запись банка |
| `BR15:5->3` (локально, `data/reactions/He--Li/reactions.json#L241`) | Li+ + He(2^3P) → Li+ + He(2^3S) | `heavy_quenching` | σ(E), строка 6642 (локально, `data/reactions/He--Li/cross_sections.csv#L6642`); k(T), строка 974 (локально, `data/reactions/He--Li/rate_coefficients.csv#L974`) | запись банка |
| `BR15:3->6` (локально, `data/reactions/He--Li/reactions.json#L258`) | Li+ + He(2^3S) → Li(2p) + He+ | `charge_exchange` | σ(E), строка 6880 (локально, `data/reactions/He--Li/cross_sections.csv#L6880`); k(T), строка 569 (локально, `data/reactions/He--Li/rate_coefficients.csv#L569`) | запись банка |
| `BR15:6->3` (локально, `data/reactions/He--Li/reactions.json#L275`) | Li(2p) + He+ → Li+ + He(2^3S) | `charge_exchange` | σ(E), строка 7161 (локально, `data/reactions/He--Li/cross_sections.csv#L7161`); k(T), строка 1217 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1217`) | запись банка |
| `BR15:4->6` (локально, `data/reactions/He--Li/reactions.json#L292`) | Li+ + He(2^1S) → Li(2p) + He+ | `charge_exchange` | σ(E), строка 7441 (локально, `data/reactions/He--Li/cross_sections.csv#L7441`); k(T), строка 731 (локально, `data/reactions/He--Li/rate_coefficients.csv#L731`) | запись банка |
| `BR15:6->4` (локально, `data/reactions/He--Li/reactions.json#L309`) | Li(2p) + He+ → Li+ + He(2^1S) | `charge_exchange` | σ(E), строка 7940 (локально, `data/reactions/He--Li/cross_sections.csv#L7940`); k(T), строка 1298 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1298`) | запись банка |
| `BR15:4->7` (локально, `data/reactions/He--Li/reactions.json#L326`) | Li+ + He(2^1S) → Li+ + He(2^1P) | `heavy_quenching` | σ(E), строка 8438 (локально, `data/reactions/He--Li/cross_sections.csv#L8438`); k(T), строка 812 (локально, `data/reactions/He--Li/rate_coefficients.csv#L812`) | запись банка |
| `BR15:7->4` (локально, `data/reactions/He--Li/reactions.json#L343`) | Li+ + He(2^1P) → Li+ + He(2^1S) | `heavy_quenching` | σ(E), строка 9660 (локально, `data/reactions/He--Li/cross_sections.csv#L9660`); k(T), строка 1622 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1622`) | запись банка |
| `BR15:5->6` (локально, `data/reactions/He--Li/reactions.json#L360`) | Li+ + He(2^3P) → Li(2p) + He+ | `charge_exchange` | σ(E), строка 10881 (локально, `data/reactions/He--Li/cross_sections.csv#L10881`); k(T), строка 1055 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1055`) | запись банка |
| `BR15:6->5` (локально, `data/reactions/He--Li/reactions.json#L377`) | Li(2p) + He+ → Li+ + He(2^3P) | `charge_exchange` | σ(E), строка 11225 (локально, `data/reactions/He--Li/cross_sections.csv#L11225`); k(T), строка 1379 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1379`) | запись банка |
| `BR15:6->7` (локально, `data/reactions/He--Li/reactions.json#L394`) | Li(2p) + He+ → Li+ + He(2^1P) | `charge_exchange` | σ(E), строка 11568 (локально, `data/reactions/He--Li/cross_sections.csv#L11568`); k(T), строка 1460 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1460`) | запись банка |
| `BR15:7->6` (локально, `data/reactions/He--Li/reactions.json#L411`) | Li+ + He(2^1P) → Li(2p) + He+ | `charge_exchange` | σ(E), строка 12788 (локально, `data/reactions/He--Li/cross_sections.csv#L12788`); k(T), строка 1703 (локально, `data/reactions/He--Li/rate_coefficients.csv#L1703`) | запись банка |
| `S23:He3S_Li:PI_model` (локально, `data/reactions/He--Li/reactions.json#L428`) | He(2^3S) + Li(2s) → He + Li+ + e | `penning` | σ(E), строка 14007 (локально, `data/reactions/He--Li/cross_sections.csv#L14007`) | оценка, по умолчанию выключена; Sixt2023 |
| `S23:He1S_Li:PI_model` (локально, `data/reactions/He--Li/reactions.json#L448`) | He(2^1S) + Li(2s) → He + Li+ + e | `penning` | σ(E), строка 14248 (локально, `data/reactions/He--Li/cross_sections.csv#L14248`) | оценка, по умолчанию выключена; Sixt2023 |
| `S23:He3P_Li:PI_model` (локально, `data/reactions/He--Li/reactions.json#L468`) | He(2^3P) + Li(2s) → He + Li+ + e | `penning` | σ(E), строка 14489 (локально, `data/reactions/He--Li/cross_sections.csv#L14489`) | оценка, по умолчанию выключена |
| `D20:HeLi:1` (локально, `data/reactions/He--Li/reactions.json#L486`) | He(2^1S) + Li(2s) → He + Li+ + e | `penning` | σ(E), строка 14730 (локально, `data/reactions/He--Li/cross_sections.csv#L14730`) | оценка, по умолчанию выключена; Dulitz2020 |
| `D20:HeLi:2` (локально, `data/reactions/He--Li/reactions.json#L506`) | He(2^1S) + Li_0:2p_1_2 → He + Li+ + e | `penning` | σ(E), строка 14812 (локально, `data/reactions/He--Li/cross_sections.csv#L14812`) | оценка, по умолчанию выключена; Dulitz2020 |
| `D20:HeLi:3` (локально, `data/reactions/He--Li/reactions.json#L526`) | He(2^1S) + Li_0:2p_3_2 → He + Li+ + e | `penning` | σ(E), строка 14894 (локально, `data/reactions/He--Li/cross_sections.csv#L14894`) | оценка, по умолчанию выключена; Dulitz2020 |
| `D20:HeLi:4` (локально, `data/reactions/He--Li/reactions.json#L546`) | He(2^3S) + Li(2s) → He + Li+ + e | `penning` | σ(E), строка 14976 (локально, `data/reactions/He--Li/cross_sections.csv#L14976`) | оценка, по умолчанию выключена; Dulitz2020 |
| `D20:HeLi:5` (локально, `data/reactions/He--Li/reactions.json#L566`) | He(2^3S) + Li_0:2p_1_2 → He + Li+ + e | `penning` | σ(E), строка 15058 (локально, `data/reactions/He--Li/cross_sections.csv#L15058`) | оценка, по умолчанию выключена; Dulitz2020 |
| `D20:HeLi:6` (локально, `data/reactions/He--Li/reactions.json#L586`) | He(2^3S) + Li_0:2p_3_2 → He + Li+ + e | `penning` | σ(E), строка 15140 (локально, `data/reactions/He--Li/cross_sections.csv#L15140`) | оценка, по умолчанию выключена; Dulitz2020 |
