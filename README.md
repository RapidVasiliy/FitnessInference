# FitnessInference

Этот репозиторий содержит модуль фильтрации FASTA из архива FitnessInference. Он читает обычные и gzip-сжатые файлы, отбирает записи по метаданным заголовка и записывает результат в обычный FASTA с сохранением порядка.

Установите зависимость командой `python -m pip install -r requirements.txt`. Для заголовков вида `>sample|2024-01-15 описание` дата находится в поле с индексом 1.

```python
from fasta_filter import FastaFilter

records = FastaFilter("samples.fasta.gz", {"date": 1})
records.apply(records.filter_date("2024-01-01", "2024-02-01"), "january.fasta")
```

Начальная дата входит в интервал, конечная исключается. Импорт модуля не запускает обработку файлов. Исходные имена классов `filter` и `flu_filter` доступны для совместимости.
